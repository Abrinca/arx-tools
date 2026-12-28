import json
import logging
import os
import shutil

from Bio import SeqIO

from arx_tools.check_v3 import check_genome_v3
from arx_tools.import_genome import import_genome

from helpers import FolderStructureTestCase, TEST_DATA, requires_test_data, write_import_dir

logging.basicConfig(level=logging.INFO)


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
        with open(f'{src}/annot.fna', 'w') as f:
            f.write('>other_1\nACGT\n')
        with self.assertRaisesRegex(AssertionError, 'different contig IDs'):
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
        """The contigs are called differently in the fna and the gbk."""
        with self.assertRaisesRegex(AssertionError, 'different contig IDs'):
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
        """Bakta renames contigs by default, so its gbff does not match the original assembly."""
        with self.assertRaisesRegex(AssertionError, 'different contig IDs'):
            self.check('bakta', 'thomas', 'thomas-1.1', 'import-settings-bakta.json')

    @requires_test_data('ncbi-convert/FAM3257.gbk')
    def test_ncbi(self):
        src = f'{self.tmp}/import'
        os.makedirs(src)
        for suffix in ('faa', 'ffn', 'fna', 'gbk', 'gff'):  # the folder contains several genomes
            shutil.copy(f'{TEST_DATA}/ncbi-convert/FAM3257.{suffix}', src)
        import_genome(folder_structure_dir=self.fs, import_dir=src, organism='FAM3257', genome='FAM3257-NCBI.1', rename=True)
        self.assert_v3('FAM3257', 'FAM3257-NCBI.1')
