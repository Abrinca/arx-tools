import importlib
import json
import logging
import os
import shutil

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from arx_tools.check_v3 import check_genome_v3
from arx_tools.import_genome import import_genome
from arx_tools.rename_eggnog import EGGNOG_VERSIONS

from helpers import FolderStructureTestCase, TEST_DATA, requires_test_data, write_import_dir

logging.basicConfig(level=logging.INFO)

# the package has a function of this name
_module = importlib.import_module('arx_tools.import_genome')
ImportException, find_duplicate_names = _module.ImportException, _module.find_duplicate_names


def write_fasta(path: str, records: list[tuple[str, str]]):
    with open(path, 'w') as f:
        f.writelines(f'>{id}\n{seq}\n' for id, seq in records)


class ImportTestCase(FolderStructureTestCase):
    def assert_v3(self, organism: str, genome: str):
        result = check_genome_v3(self.genome_dir(organism, genome), genome, deep=True)
        self.assertTrue(result.is_v3, result.issues)
        self.assertEqual(result.pending_files, [])


class TestImport(ImportTestCase):
    """Small made-up genomes: need neither test-data/ nor network access."""

    def import_genome(self, import_dir: str, genome: str = 'STRAIN.1', **kwargs) -> str:
        import_genome(folder_structure_dir=self.fs, import_dir=import_dir, organism='STRAIN', genome=genome, **kwargs)
        return self.genome_dir('STRAIN', genome)

    def write_foreign(self, name: str = 'import') -> str:
        return write_import_dir(f'{self.tmp}/{name}', [('contig_1', ['OLD_00001', 'OLD_00002']), ('contig_2', ['OLD_00003'])])

    @staticmethod
    def contigs(import_dir: str) -> list[str]:
        return [str(rec.seq) for rec in SeqIO.parse(f'{import_dir}/annot.gbk', 'genbank')]

    def assert_canonical(self, genome_dir: str, genome: str):
        with open(f'{genome_dir}/genome.json') as f:
            data = json.load(f)
        self.assertEqual(data['identifier'], genome)
        locus_tags = [f'{genome}_00000{i}' for i in (1, 2, 3)]
        contigs = [f'{genome}_scf1', f'{genome}_scf2']

        def ids(key, format='fasta'):
            return [rec.id for rec in SeqIO.parse(f'{genome_dir}/{data[key]}', format)]

        self.assertEqual(ids('assembly_fasta_file'), contigs)
        self.assertEqual(ids('cds_tool_gbk_file', 'genbank'), contigs)
        self.assertEqual([i.rsplit('|', 1)[-1] for i in ids('cds_tool_faa_file')], locus_tags)
        self.assertEqual([i.rsplit('|', 1)[-1] for i in ids('cds_tool_ffn_file')], locus_tags)
        with open(f'{genome_dir}/{data["cds_tool_gff_file"]}') as f:
            gff = f.read()
        for name in contigs + locus_tags:
            self.assertIn(name, gff)

    def test_rename(self):
        genome_dir = self.import_genome(self.write_foreign(), rename=True)
        self.assert_canonical(genome_dir, 'STRAIN.1')
        self.assert_v3('STRAIN', 'STRAIN.1')
        with open(f'{self.fs}/organisms/STRAIN/organism.json') as f:
            organism = json.load(f)
        self.assertEqual((organism['name'], organism['taxid'], organism['representative']), ('STRAIN', 2097, 'STRAIN.1'))

    def test_canonical_names_without_rename(self):
        src = write_import_dir(f'{self.tmp}/import', [
            ('STRAIN.1_scf1', ['STRAIN.1_000001', 'STRAIN.1_000002']), ('STRAIN.1_scf2', ['STRAIN.1_000003'])])
        self.assert_canonical(self.import_genome(src), 'STRAIN.1')

    def test_foreign_names_without_rename(self):
        """Deliberate: other contig IDs or locus tags are refused unless rename is set."""
        with self.assertRaisesRegex(ValueError, "Contig ID 'contig_1' .*--rename"):
            self.import_genome(self.write_foreign())
        src = write_import_dir(f'{self.tmp}/locus-tags', [('STRAIN.1_scf1', ['OLD_00001'])])
        with self.assertRaisesRegex(ValueError, 'Locus tag prefix .*--rename'):
            self.import_genome(src)
        self.assertFalse(os.path.exists(self.genome_dir('STRAIN', 'STRAIN.1')))

    def test_import_twice(self):
        src = self.write_foreign()
        self.import_genome(src, rename=True)
        with self.assertRaisesRegex(SystemExit, 'already imported'):
            self.import_genome(src, rename=True)
        self.assert_canonical(self.import_genome(src, genome='STRAIN.2', rename=True), 'STRAIN.2')

    def test_custom_annotations(self):
        src = self.write_foreign()
        with open(f'{src}/annot.KG', 'w') as f:
            f.write('OLD_00001\tK00001\nOLD_00003\tK00003\n')
        genome_dir = self.import_genome(src, rename=True)
        with open(f'{genome_dir}/annot.KG') as f:
            self.assertEqual(f.read(), 'STRAIN.1_000001\tK00001\nSTRAIN.1_000003\tK00003\n')

    def test_fna_does_not_match_gbk(self):
        src = self.write_foreign()
        contig_1, contig_2 = self.contigs(src)
        for name, fna in {
            'other sequence': [('contig_1', contig_1[:-3]), ('contig_2', contig_2)],
            'missing contig': [('contig_1', contig_1)],
            'extra contig': [('contig_1', contig_1), ('contig_2', contig_2), ('contig_3', 'ACGT')],
        }.items():
            with self.subTest(name):
                write_fasta(f'{src}/annot.fna', fna)
                with self.assertRaisesRegex(ImportException, 'do not contain the same contigs'):
                    self.import_genome(src, rename=True)
        write_fasta(f'{src}/annot.fna', [('contig_1', contig_1), ('contig_2', contig_2), ('contig_1', contig_1)])
        with self.assertRaisesRegex(ImportException, 'several contigs with the same ID: 1 .contig_1'):
            self.import_genome(src, rename=True)
        self.assertFalse(os.path.exists(self.genome_dir('STRAIN', 'STRAIN.1')))

    def test_fna_with_swapped_contig_ids(self):
        """The IDs are the same in both files, but mean different contigs: trust the sequences and say so."""
        src = self.write_foreign()
        contig_1, contig_2 = self.contigs(src)
        write_fasta(f'{src}/annot.fna', [('contig_2', contig_1), ('contig_1', contig_2)])
        with self.assertLogs(level='WARNING') as logs:
            genome_dir = self.import_genome(src, rename=True)
        self.assertTrue(any('Matched by sequence' in message for message in logs.output), logs.output)
        with open(f'{genome_dir}/annot.fna') as f:
            self.assertEqual(f.read(), f'>STRAIN.1_scf1\n{contig_1}\n>STRAIN.1_scf2\n{contig_2}\n')

    def test_inconsistent_files(self):
        """Names that look right are not enough: all files must describe the same genes."""
        src = write_import_dir(f'{self.tmp}/import', [('STRAIN.1_scf1', ['STRAIN.1_000001', 'STRAIN.1_000002'])])
        a, b, x = 'STRAIN.1_000001', 'STRAIN.1_000002', 'STRAIN.1_000009'
        for file, records, error in [
            ('annot.faa', [(a, 'MAK')], 'genes of the GBK are missing: 1 .STRAIN.1_000002'),
            ('annot.faa', [(a, 'MAK'), (b, 'MAK'), (x, 'MAK')], 'not in the GBK: 1 .STRAIN.1_000009'),
            ('annot.faa', [(a, 'MAK'), (b, 'MWW')], 'another sequence than in the GBK: 1 .STRAIN.1_000002'),
            ('annot.faa', [(a, 'MAK'), (b, 'MAK'), (a, 'MAK')], 'more than once: 1 .STRAIN.1_000001'),
            ('annot.ffn', [(a, 'ATGGCTAAATAA'), (b, 'ATGTGGTAA')], 'another sequence than in the GBK: 1 .STRAIN.1_000002'),
            ('annot.fna', [('STRAIN.1_scf1', 'ATGGCTAAATAA')], 'another sequence than in the GBK: 1 .STRAIN.1_scf1'),
        ]:
            with self.subTest(file=file, error=error):
                write_fasta(f'{src}/{file}', records)
                with self.assertRaisesRegex(ImportException, f'{file}: .*{error}'):
                    self.import_genome(src)
                os.remove(f'{src}/{file}')
        with open(f'{src}/annot.KG', 'w') as f:
            f.write(f'{x}\tK00001\n')
        with self.assertRaisesRegex(ImportException, 'annot.KG: .*STRAIN.1_000009'):
            self.import_genome(src)
        self.assertFalse(os.path.exists(self.genome_dir('STRAIN', 'STRAIN.1')))

    def test_duplicate_names_in_gbk(self):
        """The names must be unique, also before renaming: genes with the same name would get the same new name."""
        a, b = 'STRAIN.1_000001', 'STRAIN.1_000002'
        for name, contigs, error in [
            ('same contig', [('STRAIN.1_scf1', [a, a])], f'same locus tag: 1 .{a}'),
            ('other contig', [('STRAIN.1_scf1', [a]), ('STRAIN.1_scf2', [a])], f'same locus tag: 1 .{a}'),
            ('contigs', [('STRAIN.1_scf1', [a]), ('STRAIN.1_scf1', [b])], 'same ID: 1 .STRAIN.1_scf1'),
        ]:
            src = write_import_dir(f'{self.tmp}/{name}', contigs)
            for rename in (False, True):
                with self.subTest(name, rename=rename), self.assertRaisesRegex(ImportException, error):
                    self.import_genome(src, rename=rename)
        self.assertFalse(os.path.exists(self.genome_dir('STRAIN', 'STRAIN.1')))

    def test_find_duplicate_names(self):
        """A gene can have several features, with or without a gene feature."""
        def duplicates(*features) -> set:
            rec = SeqRecord(Seq('A' * 100), id='contig')
            rec.features = [SeqFeature(FeatureLocation(start, end, strand), type=type_, qualifiers={'locus_tag': ['A_1']})
                            for type_, start, end, strand in features]
            return find_duplicate_names([rec])[1]

        gene, cds = ('gene', 0, 60, 1), ('CDS', 0, 30, 1)
        for features in ([gene, cds], [gene, cds, ('CDS', 40, 60, 1)], [cds, ('CDS', 9, 30, 1)], [cds, ('misc_feature', 50, 60, 1)]):
            self.assertEqual(duplicates(*features), set(), features)
        for features in ([gene, gene], [cds, ('CDS', 40, 60, 1)], [cds, ('tRNA', 40, 60, 1)], [cds, ('CDS', 9, 30, -1)],
                         [('CDS', 70, 90, 1), gene]):
            self.assertEqual(duplicates(*features), {'A_1'}, features)

    def test_eggnog_3_is_refused(self):
        src = write_import_dir(f'{self.tmp}/import', [('STRAIN.1_scf1', ['STRAIN.1_000001'])])
        v2, v3 = EGGNOG_VERSIONS['eggnog-2.1.2'], EGGNOG_VERSIONS['eggnog-3.0.0']
        for name, header in {'version': f'## emapper-3.0.1\n{v2}', 'columns': v3, 'both': f'## emapper-3.0.0\n##\n{v3}'}.items():
            with open(f'{src}/annot.emapper.annotations', 'w') as f:
                f.write(header + 'STRAIN.1_000001' + '\t-' * 21 + '\n')
            for rename in (False, True):
                with self.subTest(name, rename=rename), \
                        self.assertRaisesRegex(ImportException, 'annot.emapper.annotations: eggNOG-mapper 3 is not supported yet'):
                    self.import_genome(src, rename=rename, check_files=False)
        self.assertFalse(os.path.exists(self.genome_dir('STRAIN', 'STRAIN.1')))

        with open(f'{src}/annot.emapper.annotations', 'w') as f:
            f.write(f'## emapper-2.1.12\n{v2}STRAIN.1_000001' + '\t-' * 20 + '\n')
        with open(f'{self.import_genome(src)}/genome.json') as f:
            self.assertEqual(json.load(f)['custom_annotations'][0]['type'], 'eggnog-2.1.2')

    def test_rename_files_in_subfolders(self):
        """
        Import settings can put files into subfolders. They must be renamed, too: here, the old locus tags are valid
        names, but renaming gives them to other genes.
        """
        src = write_import_dir(f'{self.tmp}/import', [('contig_1', ['STRAIN.1_000002', 'STRAIN.1_000001'])])
        write_fasta(f'{src}/annot.faa', [('STRAIN.1_000001 second', 'MAK'), ('STRAIN.1_000002 first', 'MAK')])
        settings = {
            'import_actions': [{'type': 'copy', 'from': '*', 'to': '2_cds/{original_path}', 'expected': True}],
            'file_finder': {'gbk': {'glob': '2_cds/*.gbk', 'expected': 1}, 'faa': {'glob': '2_cds/*.faa', 'expected': 1}},
        }
        genome_dir = self.import_genome(src, rename=True, import_settings=settings)
        with open(f'{genome_dir}/2_cds/annot.faa') as f:
            self.assertEqual(f.read(), '>STRAIN.1_000002 second\nMAK\n>STRAIN.1_000001 first\nMAK\n')

    def test_fna_with_other_contig_ids(self):
        """Bakta renames contigs by default: match the original assembly by sequence. Its contig_2 is contig_1 in the gbk."""
        src = self.write_foreign()
        contig_1, contig_2 = self.contigs(src)
        with open(f'{src}/annot.fna', 'w') as f:
            f.write(f'>contig_3\n{contig_2.lower()}\n>contig_2 length=24\n{contig_1}\n')
        genome_dir = self.import_genome(src, rename=True)
        with open(f'{genome_dir}/annot.fna') as f:
            self.assertEqual(f.read(), f'>STRAIN.1_scf2\n{contig_2.lower()}\n>STRAIN.1_scf1 length=24\n{contig_1}\n')
        self.assert_v3('STRAIN', 'STRAIN.1')

    def write_bakta(self) -> str:
        """
        Bakta writes regulatory elements to the ffn with a random locus tag, but has no locus tag for them in the gbff.
        https://github.com/oschwengers/bakta/issues/447
        """
        src = write_import_dir(f'{self.tmp}/import', [('contig_1', ['STRAIN.1_00001', 'STRAIN.1_00002'])],
                               comment='Annotated with Bakta\nSoftware: v1.12.0\nDatabase: v6.0, light\n')
        with open(f'{src}/annot.ffn', 'w') as f:
            f.write('>STRAIN.1_00001 test protein\nATGGCTAAATAA\n'
                    '>LCJCKJPHMJ_67 Ribosomal protein L10 leader\nTATATG\nTTGTAT\n'
                    '>STRAIN.1_00002 test protein\nATGGCTAAATAA\n')
        return src

    def test_bakta_regulatory_elements(self):
        with self.assertLogs(level='WARNING') as logs:
            genome_dir = self.import_genome(self.write_bakta(), rename=True)
        self.assertTrue(any('LCJCKJPHMJ_67' in message for message in logs.output), logs.output)
        with open(f'{genome_dir}/annot.ffn') as f:
            self.assertEqual(f.read(), '>STRAIN.1_000001 test protein\nATGGCTAAATAA\n>STRAIN.1_000002 test protein\nATGGCTAAATAA\n')

    def test_bakta_wrong_ffn(self):
        """Only entries with another prefix are skipped: a gene that is missing in the gbff is an error."""
        src = self.write_bakta()
        with open(f'{src}/annot.ffn', 'a') as f:
            f.write('>STRAIN.1_00099 test protein\nATGGCTAAATAA\n')
        with self.assertRaisesRegex(ValueError, 'STRAIN.1_00099'):
            self.import_genome(src, rename=True)

    def test_multiple_gbks(self):
        src = self.write_foreign()
        shutil.copy(f'{src}/annot.gbk', f'{src}/other.gbk')
        with self.assertRaisesRegex(Exception, 'Found 2, not 1 files'):
            self.import_genome(src, rename=True)


class TestRealGenomes(ImportTestCase):
    """The output of various annotation tools and import settings; may look up taxids at NCBI."""

    def check(self, import_dir: str, organism: str, genome: str, settings: str = None, rename: bool = True):
        import_genome(folder_structure_dir=self.fs, import_dir=f'{TEST_DATA}/{import_dir}', organism=organism, genome=genome,
                      rename=rename, import_settings=f'{TEST_DATA}/{settings}' if settings else None)
        self.assert_v3(organism, genome)

    @requires_test_data('pgap-good')
    def test_pgap_good(self):
        self.check('pgap-good', 'STRAIN', 'STRAIN.1')

    @requires_test_data('pgap-bad')
    def test_pgap_bad(self):
        self.check('pgap-bad', 'STRAIN', 'STRAIN.1')

    @requires_test_data('prokka-good')
    def test_prokka_good(self):
        self.check('prokka-good', 'STRAIN', 'STRAIN.1')

    @requires_test_data('prokka-good')
    def test_prokka_good_without_rename(self):
        with self.assertRaisesRegex(ValueError, '--rename'):
            self.check('prokka-good', 'STRAIN', 'STRAIN.1', rename=False)

    @requires_test_data('prokka-bad')
    def test_prokka_bad(self):
        self.check('prokka-bad', 'STRAIN', 'STRAIN.1')

    @requires_test_data('no-underline')
    def test_no_underline(self):
        """The contigs are called differently in the fna and the gbk: they are matched by sequence."""
        self.check('no-underline', 'BLU', 'BLU.1')

    @requires_test_data('prokka-good', 'alternative-config2.json')
    def test_advanced_config(self):
        self.check('prokka-good', 'STRAIN', 'STRAIN.1', 'alternative-config2.json')

    @requires_test_data('simone', 'import-config-agroscope2.json')
    def test_simone_config(self):
        self.check('simone', 'FAM24234', 'FAM24234-i1-2.1', 'import-config-agroscope2.json')

    @requires_test_data('Dog002_mouth-p1-1.1', 'import-config-hatice-staph.json')
    def test_hatice_config(self):
        self.check('Dog002_mouth-p1-1.1', 'Dog002_mouth', 'Dog002_mouth-p1-1.1', 'import-config-hatice-staph.json')

    @requires_test_data('117', 'import-config-hatice-staph-ncbi.json')
    def test_hatice_ncbi(self):
        self.check('117', '117', '117', 'import-config-hatice-staph-ncbi.json')

    @requires_test_data('subdir', 'import-config-subdir2.json')
    def test_subdir_config(self):
        self.check('subdir', 'FAM24234', 'FAM24234-i1-2.1', 'import-config-subdir2.json')

    @requires_test_data('DSM22211-i1-1.1', 'import-config-DSM22211-2.json')
    def test_DSM22211(self):
        self.check('DSM22211-i1-1.1', 'DSM22211', 'DSM22211-i1-1.1', 'import-config-DSM22211-2.json')

    @requires_test_data('bakta', 'import-settings-bakta.json')
    def test_bakta(self):
        """The settings use the original assembly, but Bakta has renamed its contigs."""
        self.check('bakta', 'thomas', 'thomas-1.1', 'import-settings-bakta.json')

    @requires_test_data('ncbi-convert/FAM3257.gbk')
    def test_ncbi(self):
        src = f'{self.tmp}/import'
        os.makedirs(src)
        for suffix in ('faa', 'ffn', 'fna', 'gbk', 'gff'):  # the folder contains several genomes
            shutil.copy(f'{TEST_DATA}/ncbi-convert/FAM3257.{suffix}', src)
        import_genome(folder_structure_dir=self.fs, import_dir=src, organism='FAM3257', genome='FAM3257-NCBI.1', rename=True)
        self.assert_v3('FAM3257', 'FAM3257-NCBI.1')
