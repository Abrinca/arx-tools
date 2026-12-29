"""Input that used to be lost, changed or misread without an error."""
import contextlib
import importlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
from unittest import mock

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, FeatureLocation, SeqFeature

from arx_tools import GenBankFile, GffFile
from arx_tools.check_v3 import check_genome_v3
from arx_tools.download_ncbi_genome import rename_ncbi_files
from arx_tools.folder_looper import FolderLooper
from arx_tools.genbank_to_fasta import translate_like_bakta
from arx_tools.import_orthofinder import _get_gene_id_to_name_dict
from helpers import FolderStructureTestCase, write_import_dir

import_module = importlib.import_module('arx_tools.import_genome')  # the package has a function of this name
update_module = importlib.import_module('arx_tools.update_folder_structure')
ImportException = import_module.ImportException

A, B, C = 'S.1_000001', 'S.1_000002', 'S.1_000003'
BUSCO = '''# BUSCO version is: 5.8.0
# The lineage dataset is: bacteria_odb10 (Creation date: 2024-01-08, number of genomes: 4085, number of BUSCOs: 124)
\t120\tComplete BUSCOs (C)\t(of which 3 contain internal stop codons)
\t119\tComplete and single-copy BUSCOs (S)
\t1\tComplete and duplicated BUSCOs (D)
\t1\tFragmented BUSCOs (F)
\t3\tMissing BUSCOs (M)
\t124\tTotal BUSCO groups searched
'''


class ImportTestCase(FolderStructureTestCase):
    def setUp(self):
        super().setUp()
        self.src = write_import_dir(f'{self.tmp}/import', [('S.1_scf1', [A, B, C])])
        self.dir = self.genome_dir('S', 'S.1')

    def write(self, file: str, content: str):
        with open(f'{self.src}/{file}', 'w') as f:
            f.write(content)

    def edit_gbk(self, edit):
        records = list(SeqIO.parse(f'{self.src}/annot.gbk', 'genbank'))
        edit(records)
        with open(f'{self.src}/annot.gbk', 'w') as f:
            SeqIO.write(records, f, 'genbank')

    def import_genome(self, **kwargs) -> dict:
        import_module.import_genome(self.src, self.fs, organism='S', genome='S.1', **kwargs)
        with open(f'{self.dir}/genome.json') as f:
            return json.load(f)

    def assert_refused(self, error: str, **kwargs):
        with self.assertRaisesRegex(ImportException, error):
            self.import_genome(**kwargs)
        self.assertFalse(os.path.exists(self.dir))


class TestImport(ImportTestCase):
    def test_ambiguous_files(self):
        for files in (['a.emapper.annotations', 'b.eggnog'], ['x.faa', 'y.faa'], ['x.ffn', 'y.ffn'], ['x.fna', 'y.fna'],
                      ['x_busco.txt', 'y_busco.txt']):
            for file in files:
                self.write(file, '')
            with self.subTest(files):
                self.assert_refused(f'Found 2 .* files, but only one can be used: {files[0]}, {files[1]}')
            for file in files:
                os.remove(f'{self.src}/{file}')

    def test_cut_off_genbank_file(self):
        """Without the .fna, nothing else shows that a part of the last contig is missing."""
        with open(f'{self.src}/annot.gbk') as f:
            content = f.read()
        in_sequence = content.rindex('ORIGIN') + 40
        for end in (in_sequence, content.rindex('//')):
            self.write('annot.gbk', content[:end])
            for rename in (True, False):
                with self.subTest(end=end, rename=rename), self.assertRaisesRegex(ImportException, 'annot.gbk is incomplete'):
                    self.import_genome(rename=rename)
                self.assertFalse(os.path.exists(self.dir))
        self.write('annot.gbk', content + '\n\n')
        self.import_genome(rename=True)

    def test_genes_without_locus_tag(self):
        def remove_tag(types):
            def edit(records):
                for feature in records[0].features:
                    if feature.type in types and feature.qualifiers['locus_tag'] == [B]:
                        del feature.qualifiers['locus_tag']
            return edit
        self.edit_gbk(remove_tag(['gene', 'CDS']))
        for rename in (False, True):
            self.assert_refused(r'coding genes without a locus tag: 1 \(S.1_scf1:13..24\)', rename=rename)

    def test_rna_without_locus_tag(self):
        def edit(records):
            feature = next(f for f in records[0].features if f.type == 'CDS')
            feature.type = 'tRNA'
            del feature.qualifiers['locus_tag']
        self.edit_gbk(edit)
        with self.assertLogs(level='WARNING') as logs:
            self.import_genome()
        self.assertTrue(any('RNA genes without a locus tag' in message for message in logs.output), logs.output)

    def test_no_genes(self):
        self.edit_gbk(lambda records: records[0].features.__delitem__(slice(1, None)))
        self.assert_refused('no genes with a locus tag')

    def test_busco(self):
        self.write('a_busco.txt', 'something else')
        self.assert_refused('Failed to read the BUSCO file a_busco.txt')
        self.write('a_busco.txt', BUSCO)
        busco = self.import_genome()['BUSCO']
        self.assertEqual([busco[k] for k in 'CSDFMT'], [120, 119, 1, 1, 3, 124])

    def test_date_of_annotations(self):
        for rename in (False, True):
            self.write('annot.KG', f'{A}\tK00001\n')
            os.utime(f'{self.src}/annot.KG', (1.5e9, 1.5e9))
            self.assertEqual(self.import_genome(rename=rename)['custom_annotations'][0]['date'], '2017-07-14')
            shutil.rmtree(f'{self.fs}/organisms/S')

    def test_accession_differs(self):
        """Arx reads the ACCESSION, not the VERSION."""
        with open(f'{self.src}/annot.gbk') as f:
            content = f.read()
        self.write('annot.gbk', content.replace('ACCESSION   S.1_scf1', 'ACCESSION   NZ_ABC01'))
        with self.assertRaisesRegex(ValueError, "'NZ_ABC01'"):
            self.import_genome()
        self.import_genome(rename=True)

    def test_short_gene_numbers(self):
        self.src = write_import_dir(f'{self.tmp}/short', [('S.1_scf1', ['S.1_1', 'S.1_2'])])
        self.import_genome()
        self.assertTrue(check_genome_v3(self.dir, 'S.1', deep=True).is_v3)

    def test_failed_copy_leaves_nothing(self):
        write_import_dir(f'{self.tmp}/other', [('S.0_scf1', ['S.0_000001'])])
        copytree = shutil.copytree

        def disk_full(src, dst, **kwargs):
            copytree(src, dst, **kwargs)
            raise OSError('disk full')

        def fail():
            with mock.patch.object(import_module.shutil, 'copytree', disk_full), self.assertRaisesRegex(OSError, 'disk full'):
                self.import_genome()

        fail()
        self.assertEqual(os.listdir(f'{self.fs}/organisms'), [])
        import_module.import_genome(f'{self.tmp}/other', self.fs, organism='S', genome='S.0')
        fail()
        self.assertEqual(os.listdir(f'{self.fs}/organisms/S/genomes'), ['S.0'])
        with open(f'{self.fs}/organisms/S/organism.json') as f:
            self.assertEqual(json.load(f)['representative'], 'S.0')
        self.import_genome()

    def test_failure_keeps_other_imports(self):
        """Another import, running at the same time, finishes while this one copies its files."""
        copytree, mkdir, calls = shutil.copytree, os.mkdir, []

        def finished(genome):
            os.makedirs(f'{self.fs}/organisms/S/genomes/{genome}')
            with open(f'{self.fs}/organisms/S/genomes/{genome}/genome.json', 'w') as f:
                f.write('{}')

        def same_genome(path, *args, **kwargs):
            if str(path) == self.dir and not calls:
                calls.append(path)
                finished('S.1')
            mkdir(path, *args, **kwargs)

        with mock.patch.object(import_module.os, 'mkdir', same_genome), self.assertRaisesRegex(SystemExit, 'already imported'):
            self.import_genome()
        self.assertEqual(os.listdir(self.dir), ['genome.json'])
        shutil.rmtree(f'{self.fs}/organisms/S')

        def other_genome(src, dst, **kwargs):
            copytree(src, dst, **kwargs)
            finished('S.2')
            raise OSError('disk full')

        with mock.patch.object(import_module.shutil, 'copytree', other_genome), self.assertRaisesRegex(OSError, 'disk full'):
            self.import_genome()
        self.assertEqual(os.listdir(f'{self.fs}/organisms/S/genomes'), ['S.2'])
        self.assertEqual(os.listdir(f'{self.fs}/organisms/S'), ['genomes'])

    def test_failed_write_keeps_organism_json(self):
        write_import_dir(f'{self.tmp}/other', [('S.0_scf1', ['S.0_000001'])])
        import_module.import_genome(f'{self.tmp}/other', self.fs, organism='S', genome='S.0')
        with mock.patch.object(import_module.os, 'replace', side_effect=OSError('disk full')), self.assertRaisesRegex(OSError, 'disk full'):
            self.import_genome()
        self.assertEqual(sorted(os.listdir(f'{self.fs}/organisms/S')), ['genomes', 'organism.json'])
        with open(f'{self.fs}/organisms/S/organism.json') as f:
            self.assertEqual(json.load(f)['representative'], 'S.0')

    def test_gene_without_product(self):
        def edit(records):
            for feature in records[0].features:
                if feature.type == 'CDS' and feature.qualifiers['locus_tag'] == [B]:
                    feature.qualifiers.pop('product', None)
        self.edit_gbk(edit)
        self.import_genome()
        for ext in ('faa', 'ffn'):
            self.assertEqual([r.id for r in SeqIO.parse(f'{self.dir}/annot.{ext}', 'fasta')], [A, B, C])

    def test_several_yaml_files(self):
        self.write('a.yaml', '')
        self.write('b.yaml', '')
        self.assert_refused('Found 2 yaml files')

    def test_strain_in_organism(self):
        """Bakta writes 'Vibrio cholerae X1' as organism."""
        def edit(records):
            source = records[0].features[0]
            source.qualifiers = {'organism': ['Vibrio cholerae X1'], 'strain': ['X1']}

        def lookup(name):
            assert name == 'Vibrio cholerae', f'unknown: {name}'
            return 666
        self.edit_gbk(edit)
        gbk = GenBankFile(f'{self.src}/annot.gbk')
        rename_module = importlib.import_module('arx_tools.rename_genbank')
        with mock.patch.object(rename_module, 'entrez_organism_to_taxid', side_effect=lookup):
            self.assertEqual(gbk.taxid(), 666)
        with mock.patch.object(rename_module, 'entrez_organism_to_taxid', return_value=1) as known:
            self.assertEqual(gbk.taxid(), 1)
            known.assert_called_once_with('Vibrio cholerae X1')

    def test_bakta_versions(self):
        """The comment of Bakta changed in version 1.3. An unknown format must not stop the import."""
        def set_comment(comment):
            def edit(records):
                records[0].annotations.update(comment=comment, date='08-SEP-2023')
            self.edit_gbk(edit)
            return GenBankFile(f'{self.src}/annot.gbk').metadata()[1]

        for comment, version in {
            'Annotated with Bakta (v1.0.4): https://github.com/oschwengers/bakta\n'
            'Database (v2.0): https://doi.org/10.5281/zenodo.4247252': 'v1.0.4:v2.0',
            'Annotated with Bakta\nSoftware: v1.3.3\nDatabase: v3.1\nDOI: 10.1099/mgen.0.000685': 'v1.3.3:v3.1',
            'Annotated with Bakta\nSoftware: v1.8.2\nDatabase: v5.0, Full\nDOI: x': 'v1.8.2:v5.0Full',
        }.items():
            with self.subTest(version):
                metadata = set_comment(comment)
                self.assertEqual([metadata[k] for k in ('cds_tool', 'cds_tool_version', 'cds_tool_date')], ['Bakta', version, '2023-09-08'])
        with self.assertLogs(level='WARNING') as logs:
            self.assertNotIn('cds_tool', set_comment('Annotated with Bakta 9'))
        self.assertTrue(any('unknown format' in message for message in logs.output), logs.output)
        self.import_genome()

    def test_protein_id(self):
        self.src = write_import_dir(f'{self.tmp}/bakta', [('S.1_scf1', ['S.1_00005', 'S.1_00010'])])

        def edit(records):
            for feature in records[0].features:
                if feature.type == 'CDS':
                    feature.qualifiers['protein_id'] = ['gnl|Bakta|' + feature.qualifiers['locus_tag'][0]]
        self.edit_gbk(edit)
        self.import_genome(rename=True)
        record = SeqIO.read(f'{self.dir}/annot.gbk', 'genbank')
        self.assertEqual([f.qualifiers['protein_id'][0] for f in record.features if f.type == 'CDS'],
                         [f'gnl|Bakta|{A}', f'gnl|Bakta|{B}'])


class TestGff(ImportTestCase):
    def cds_lines(self) -> list:
        gff = f'{self.tmp}/out.gff'
        GenBankFile(f'{self.src}/annot.gbk').create_gff(gff)
        with open(gff) as f:
            rows = [line.rstrip('\n').split('\t') for line in f if not line.startswith('#')]
        return [(int(r[3]), int(r[4]), r[6], r[7], r[8].split(';')[0].removeprefix('ID=')) for r in rows if r[2] == 'CDS']

    def test_parts(self):
        """One line per part, e.g. for genes that span the origin (contig length: 36)."""
        locations = {
            A: CompoundLocation([FeatureLocation(29, 36, 1), FeatureLocation(0, 5, 1)]),
            B: CompoundLocation([FeatureLocation(20, 28, -1), FeatureLocation(12, 16, -1)]),
        }

        def edit(records):
            for feature in records[0].features:
                feature.location = locations.get(feature.qualifiers.get('locus_tag', [None])[0], feature.location)
        self.edit_gbk(edit)
        self.assertEqual(self.cds_lines(), [
            (30, 36, '+', '0', A), (1, 5, '+', '2', A),
            (21, 28, '-', '0', B), (13, 16, '-', '1', B),
            (25, 36, '+', '0', C)])

    def test_partial_genes(self):
        def edit(records):
            for feature in records[0].features:
                if feature.type == 'CDS' and feature.qualifiers['locus_tag'] == [A]:
                    feature.location = FeatureLocation(BeforePosition(0), AfterPosition(12), 1)
        self.edit_gbk(edit)
        self.assertEqual(self.cds_lines()[0], (1, 12, '+', '0', A))
        with open(f'{self.tmp}/out.gff') as f:
            self.assertEqual(f.read().count('partial=true'), 1)

    def test_unique_ids(self):
        """The features of one gene, e.g. transcripts, must not have the same ID."""
        def edit(records):
            for feature in records[0].features:
                if feature.type == 'CDS':
                    feature.qualifiers['locus_tag'] = [A]
        self.edit_gbk(edit)
        self.assertEqual([line[-1] for line in self.cds_lines()], [A, f'{A}_CDS', f'{A}_CDS_2'])

    def test_features_without_locus_tag(self):
        def edit(records):
            records[0].features += [SeqFeature(FeatureLocation(10, 10, 1), type='misc_feature'),
                                    SeqFeature(FeatureLocation(10, 12, 1), type='misc_feature')]
        self.edit_gbk(edit)
        self.cds_lines()
        with open(f'{self.tmp}/out.gff') as f:
            rows = [line.rstrip().split('\t') for line in f if '\tmisc_feature\t' in line]
        self.assertEqual([(r[3], r[4], r[8].split(';')[0]) for r in rows], [
            ('10', '10', 'ID=S.1_scf1_misc_feature_11'), ('11', '12', 'ID=S.1_scf1_misc_feature_11_misc_feature')])

    def test_rename_similar_tags(self):
        with open(f'{self.tmp}/a.gff', 'w') as f:
            f.write('c\tx\tCDS\t1\t9\t.\t+\t0\tID=cds-A_1;Parent=gene-A_1;locus_tag=A_1;Note=fused with A_12\n')
        GffFile(f'{self.tmp}/a.gff').rename_by_map(out=f'{self.tmp}/b.gff', lt_map={'A_1': A})
        with open(f'{self.tmp}/b.gff') as f:
            self.assertTrue(f.read().endswith(f'\tID=cds-{A};Parent=gene-{A};locus_tag={A};Note=fused with A_12\n'))

    def test_ncbi_contig_names(self):
        """All files must use the new contig names."""
        src = write_import_dir(f'{self.tmp}/ncbi', [('NZ_X2.1', ['OLD_00001']), ('NZ_X1.1', ['OLD_00002'])])
        raw = [f'{src}/raw.fna', f'{src}/annot.gbk', f'{src}/raw.gff']
        GenBankFile(raw[1]).create_fna(raw[0])
        GenBankFile(raw[1]).create_gff(raw[2])
        out = {ext: f'{self.tmp}/S.1.{ext}' for ext in ('fna', 'gbk', 'gff', 'ffn', 'faa')}
        rename_ncbi_files(*raw, *out.values(), new_locus_tag_prefix='S.1_', scaffold_prefix='S.1_scf')
        for ext in ('fna', 'gbk', 'ffn', 'faa'):
            with open(out[ext]) as f:
                self.assertNotIn('NZ_X', f.read(), ext)
        self.assertEqual(GffFile(out['gff']).get_seqids(), ['S.1_scf1', 'S.1_scf2'])
        self.assertEqual(GenBankFile(out['gbk']).get_contig_ids(), ['S.1_scf1', 'S.1_scf2'])


class TestOther(ImportTestCase):
    def test_brackets_in_gene_names(self):
        def names(content: str) -> list:
            with open(f'{self.tmp}/x.faa', 'w') as f:
                f.write(content)
            return list(_get_gene_id_to_name_dict('x', self.tmp, 'faa').values())
        self.assertEqual(names('>a_1 GMP synthase [glutamine-hydrolyzing]\nM\n>a_2 other\nM\n'),
                         ['GMP synthase [glutamine-hydrolyzing]', 'other'])
        self.assertEqual(names('>a_1 GMP synthase [glutamine-hydrolyzing] [E. coli]\nM\n>a_2 other [E. coli]\nM\n'),
                         ['GMP synthase [glutamine-hydrolyzing]', 'other'])

    def test_ignore_markers(self):
        self.import_genome()
        for marker in ('ignore', '.ignore'):
            for folder in (f'{self.fs}/organisms/S', self.dir):
                with self.subTest(marker, folder=folder):
                    open(f'{folder}/{marker}', 'w').close()
                    self.assertEqual(list(FolderLooper(self.fs).genomes(sanity_check=False)), [])
                    os.remove(f'{folder}/{marker}')

    def test_command_line_types(self):
        code = 'from arx_tools.utils import run_cli\n' \
               'def f(genome: str = None, rename: bool = False, n: int = None): print(repr((genome, rename, n)))\n' \
               'run_cli(CLI)'

        def run(*args, cli='f'):
            return subprocess.run([sys.executable, '-c', code.replace('CLI', cli), *args], capture_output=True, text=True,
                                  cwd=os.path.dirname(os.path.dirname(__file__)))
        for args, expected in {
            ('--genome', '117.10'): ('117.10', False, None),
            ('--genome=1_10', '--rename'): ('1_10', True, None),
            ('2e5', '--rename=false', '--n=3'): ('2e5', False, 3),
            ('--genome=007', '--norename'): ('007', False, None),
            ('--genome=None',): (None, False, None),
        }.items():
            with self.subTest(args):
                self.assertEqual(run(*args).stdout.strip(), repr(expected))
        self.assertEqual(run('x', '--genome=117.10', cli='{"x": f}').stdout.strip(), repr(('117.10', False, None)))
        self.assertIn("expected true or false, got 'flase'", run('--rename=flase').stderr)
        self.assertIn("expected a whole number, got 'abc'", run('--n=abc').stderr)

    def test_command_line_annotations(self):
        """Every command must have annotations that run_cli knows; it refuses others."""
        from arx_tools.utils import run_cli
        with open(f'{os.path.dirname(os.path.dirname(__file__))}/pyproject.toml') as f:
            modules = sorted(set(re.findall(r'"?(arx_tools\.\w+):main', f.read())))
        self.assertGreater(len(modules), 10)
        for module in modules:
            with self.subTest(module), mock.patch('fire.Fire') as fire:
                importlib.import_module(module).main()
                fire.assert_called_once()
        with self.assertRaisesRegex(TypeError, 'parameter genome must be annotated'):
            run_cli(lambda genome: None)


class TestUpgrade(ImportTestCase):
    def setUp(self):
        super().setUp()
        os.makedirs(self.dir)
        for file, content in (('version.json', {'folder_structure_version': 2}), ('annotations.json', {})):
            with open(f'{self.fs}/{file}', 'w') as f:
                json.dump(content, f)

    def upgrade(self) -> str:
        with mock.patch.object(update_module, 'query_yes_no', return_value=True), \
                contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(out):
            update_module.from_2_to_3(self.fs)
        return out.getvalue()

    def version(self) -> int:
        with open(f'{self.fs}/version.json') as f:
            return json.load(f)['folder_structure_version']

    def test_unreadable_genome_json(self):
        with open(f'{self.dir}/genome.json', 'w') as f:
            f.write('{broken')
        self.assertIn('S.1: SKIPPED: genome.json is missing or cannot be read', self.upgrade())
        self.assertEqual(self.version(), 2)
        open(f'{self.dir}/ignore', 'w').close()
        self.upgrade()
        self.assertEqual(self.version(), 3)

    def test_backup_is_not_overwritten(self):
        src = write_import_dir(f'{self.tmp}/v2', [('contig_1', [A])])
        shutil.copy(f'{src}/annot.gbk', self.dir)
        GenBankFile(f'{self.dir}/annot.gbk').create_fna(f'{self.dir}/annot.fna')
        with open(f'{self.dir}/annot.faa', 'w') as f:
            f.write('>WRONG_1 x\nMAK\n')  # makes the final check fail
        with open(f'{self.dir}/genome.json', 'w') as f:
            json.dump({'identifier': 'S.1', 'cds_tool_gbk_file': 'annot.gbk', 'assembly_fasta_file': 'annot.fna',
                       'cds_tool_faa_file': 'annot.faa', 'custom_annotations': []}, f)
        for _ in range(2):
            with self.assertRaisesRegex(ValueError, 'post-check failed'):
                self.upgrade()
        with tarfile.open(f'{self.dir}/S.1_v2_backup.tar.gz') as tar:
            self.assertIn(b'LOCUS       contig_1 ', tar.extractfile('annot.gbk').read())
        self.assertTrue(os.path.isfile(f'{self.dir}/S.1_v2_backup_2.tar.gz'))


class MissingTranslationTestCase(ImportTestCase):
    """The .faa is created from the GenBank file: no protein may get lost silently."""
    BAKTA = 'Annotated with Bakta\nSoftware: v1.12.0\nDatabase: v6.0, full\n'

    def edit_cds(self, locus_tag: str, comment: str = None, **qualifiers):
        """Remove the translation of a gene, and add qualifiers"""
        def edit(records):
            if comment:
                records[0].annotations.update(comment=comment, date='28-DEC-2026')
            for feature in records[0].features:
                if feature.type == 'CDS' and feature.qualifiers['locus_tag'] == [locus_tag]:
                    feature.qualifiers.pop('translation', None)
                    feature.qualifiers.update(qualifiers)
        self.edit_gbk(edit)

    def proteins(self) -> dict:
        return {r.id: str(r.seq) for r in SeqIO.parse(f'{self.dir}/annot.faa', 'fasta')}

    def assert_import_fails(self, regex: str, **kwargs):
        with self.assertRaisesRegex((ValueError, ImportException), regex):
            self.import_genome(**kwargs)
        self.assertFalse(os.path.exists(self.dir))

    def test_normal_gene(self):
        self.edit_cds(B)
        self.assert_import_fails(f'coding genes without /translation: {B}')

    def test_incomplete_gene(self):
        """PGAP has no protein for these genes."""
        self.edit_cds(B, pseudo=[''])
        with self.assertLogs(level='WARNING') as logs:
            self.import_genome()
        self.assertIn('1 incomplete genes or pseudogenes have no protein', '\n'.join(logs.output))
        self.assertEqual(self.proteins(), {A: 'MAK', C: 'MAK'})

    def test_pseudogene_of_bakta(self):
        """Bakta writes the proteins of pseudogenes only to the .faa."""
        self.edit_cds(B, self.BAKTA, pseudogene=['unitary'])
        with self.assertLogs(level='WARNING') as logs:
            self.import_genome()
        self.assertIn('1 were translated from the DNA', '\n'.join(logs.output))
        self.assertEqual(list(self.proteins().items()), [(A, 'MAK'), (B, 'MAK'), (C, 'MAK')])

    def test_pseudogene_of_other_tool(self):
        self.edit_cds(B, pseudogene=['unknown'])
        self.import_genome()
        self.assertEqual(self.proteins(), {A: 'MAK', C: 'MAK'})

    def test_other_proteins_not_reproduced(self):
        """If the DNA gives other proteins than Bakta for normal genes, the pseudogenes would be wrong, too."""
        def edit(records):
            records[0].features[-1].qualifiers['translation'] = ['MAR']
        self.edit_cds(B, self.BAKTA, pseudogene=['unitary'])
        self.edit_gbk(edit)
        self.assert_import_fails(f'not reliable.*{C}')

    def test_pseudogene_that_cannot_be_translated(self):
        self.edit_cds(B, self.BAKTA, pseudogene=['unitary'], transl_except=['(pos:16..18,aa:Sec)'])
        self.assert_import_fails(f'translation exception: {B}')

    def test_provided_faa(self):
        self.edit_cds(B, self.BAKTA, pseudogene=['unitary'])
        self.write('annot.faa', f'>{A}\nMAK\n>{C}\nMAK\n')
        self.assert_import_fails(f"proteins of Bakta's pseudogenes are missing: 1 .{B}")
        self.write('annot.faa', f'>{A}\nMAK\n>{B}\nMAK\n>{C}\nMAK\n')
        self.import_genome()

    def test_provided_faa_normal_gene(self):
        self.edit_cds(B)
        self.write('annot.faa', f'>{A}\nMAK\n>{C}\nMAK\n')
        self.assert_import_fails(f'coding genes without a protein, neither here nor in the GBK: 1 .{B}')
        self.write('annot.faa', f'>{A}\nMAK\n>{B}\nMAK\n>{C}\nMAK\n')
        self.import_genome()

    def test_translate_like_bakta(self):
        def translate(seq: str, start: int, end: int, strand: int = 1, **qualifiers):
            return translate_like_bakta(SeqFeature(FeatureLocation(start, end, strand), type='CDS', qualifiers=qualifiers), Seq(seq))

        self.assertEqual(translate('CCCGTGGCTAAATAA', 3, 15), {'MAK'})
        self.assertEqual(translate('CCCGTGGCTAAA', 3, 12), {'MAK'})  # the end is cut off
        self.assertEqual(translate('CCCGTGGCNAAATAA', 3, 15), {'MXK'})  # GCN is always alanine, but Bakta writes X
        self.assertEqual(translate('CCGTGGCTAAATAA', 2, 14), {'MAK', 'VAK'})  # complete, or cut off?
        self.assertEqual(translate('CCATGGCTAAATAA', 2, 14), {'MAK'})
        self.assertEqual(translate('CCGGGGCTAAATAA', 2, 14), {'GAK'})
        self.assertEqual(translate('TTATTTAGCCACGGG', 0, 12, -1), {'MAK'})
        self.assertEqual(translate('TTATTTAGCCACGG', 0, 12, -1), {'MAK', 'VAK'})
        self.assertEqual(translate('CCCATGTGATAA', 3, 12, transl_table=['4']), {'MW'})
        for seq, regex in (('CCCATGTGATAA', 'internal stop'), ('CCCGGGGCTTAA', 'start codon'), ('CCCATGGCTAA', 'whole codons')):
            with self.subTest(seq), self.assertRaisesRegex(ValueError, regex):
                translate(seq, 3, len(seq))
