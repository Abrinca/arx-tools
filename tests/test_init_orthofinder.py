import os

from arx_tools.import_genome import import_genome
from arx_tools.init_orthofinder import init_orthofinder

from helpers import FolderStructureTestCase, write_import_dir


class Test(FolderStructureTestCase):
    def setUp(self):
        super().setUp()
        src = write_import_dir(f'{self.tmp}/import', [('contig_1', ['OLD_00001'])])
        for genome in ('STRAIN.1', 'STRAIN.2'):
            import_genome(folder_structure_dir=self.fs, import_dir=src, organism='STRAIN', genome=genome, rename=True)

    def test_init_orthofinder(self):
        init_orthofinder(folder_structure_dir=self.fs)
        fastas = f'{self.fs}/OrthoFinder/fastas'
        self.assertEqual(sorted(os.listdir(fastas)), ['STRAIN.1.faa', 'STRAIN.2.faa'])
        with open(f'{fastas}/STRAIN.1.faa') as f:  # follows the link
            self.assertIn('STRAIN.1_000001', f.read())

    def test_already_initialized(self):
        init_orthofinder(folder_structure_dir=self.fs)
        with self.assertRaises(SystemExit):
            init_orthofinder(folder_structure_dir=self.fs)
