import io
import os
import tempfile
from contextlib import redirect_stdout
from unittest import TestCase
from arx_tools.folder_looper import loop, FolderLooper

ROOT = os.path.dirname(os.path.dirname(__file__))
FOLDER_STRUCTURE = f'{ROOT}/folder_structure'


class Test(TestCase):
    def test_folder_looper_genomes(self):
        for genome in FolderLooper(FOLDER_STRUCTURE).genomes():
            print(genome)

    def test_folder_looper_organisms(self):
        for genome in FolderLooper(FOLDER_STRUCTURE).organisms():
            print(genome)

    def test_folder_looper_representatives(self):
        for genome in FolderLooper(FOLDER_STRUCTURE).genomes(representatives_only=True):
            print(genome)


class TestLoop(TestCase):
    """The command line entry point; uses a temporary folder structure."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = tmp.name
        self.organism = f'{self.root}/organisms/ORG'
        self.genome = f'{self.organism}/genomes/ORG.1'
        os.makedirs(self.genome)

    def loop(self, **kwargs) -> list[str]:
        out = io.StringIO()
        with redirect_stdout(out):
            loop(folder_structure_dir=self.root, sanity_check=False, **kwargs)
        return out.getvalue().splitlines()

    def test_genomes(self):
        self.assertEqual(self.loop(what='genomes'), [self.genome])

    def test_genomes_is_default(self):
        self.assertEqual(self.loop(), [self.genome])

    def test_organisms(self):
        self.assertEqual(self.loop(what='organisms'), [self.organism])

    def test_invalid(self):
        with self.assertRaises(AssertionError):
            self.loop(what='strains')
