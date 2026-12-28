import io
import json
import os
import tempfile
from contextlib import redirect_stdout
from unittest import TestCase

from schema import SchemaError

from arx_tools.folder_looper import loop, FolderLooper
from arx_tools.import_genome import import_genome

from helpers import FolderStructureTestCase, write_import_dir


class Test(FolderStructureTestCase):
    """The FolderLooper class, on two imported genomes of one organism. STRAIN.2 is the representative."""

    def setUp(self):
        super().setUp()
        src = write_import_dir(f'{self.tmp}/import', [('contig_1', ['OLD_00001'])])
        for genome in ('STRAIN.1', 'STRAIN.2'):
            import_genome(folder_structure_dir=self.fs, import_dir=src, organism='STRAIN', genome=genome, rename=True)
        self.looper = FolderLooper(self.fs)

    def genomes(self, **kwargs) -> list[str]:
        return sorted(g.identifier for g in self.looper.genomes(**kwargs))

    def test_folder_looper_genomes(self):
        self.assertEqual(self.genomes(), ['STRAIN.1', 'STRAIN.2'])

    def test_folder_looper_organisms(self):
        self.assertEqual([o.name for o in self.looper.organisms()], ['STRAIN'])

    def test_folder_looper_representatives(self):
        self.assertEqual(self.genomes(representatives_only=True), ['STRAIN.2'])

    def test_folder_looper_ignored(self):
        open(f'{self.genome_dir("STRAIN", "STRAIN.1")}/ignore', 'w').close()
        self.assertEqual(self.genomes(), ['STRAIN.2'])
        self.assertEqual(self.genomes(skip_ignored=False), ['STRAIN.1', 'STRAIN.2'])

    def test_sanity_check_missing_key(self):
        """Unknown metadata must be null, not missing."""
        path = f'{self.genome_dir("STRAIN", "STRAIN.1")}/genome.json'
        with open(path) as f:
            data = json.load(f)
        self.assertIsNone(data.pop('read_length'))
        with open(path, 'w') as f:
            json.dump(data, f)
        with self.assertRaisesRegex(SchemaError, 'read_length'):
            self.genomes()
        self.assertEqual(self.genomes(sanity_check=False), ['STRAIN.1', 'STRAIN.2'])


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
