import contextlib
import io
import json
import os

from arx_tools import import_genome
from arx_tools.check_folder_structure import check_folder_structure, check_genomes
from helpers import FolderStructureTestCase, write_import_dir


class TestCheckFolderStructure(FolderStructureTestCase):
    def setUp(self):
        super().setUp()
        for strain in ('GOOD', 'OTHER'):
            src = write_import_dir(f'{self.tmp}/{strain}', [(f'{strain}.1_scf1', [f'{strain}.1_000001', f'{strain}.1_000002'])])
            with open(f'{src}/annot.KG', 'w') as f:
                f.write(f'{strain}.1_000001\tK00001\n')
            import_genome(src, self.fs, organism=strain, genome=f'{strain}.1')
        self.dir = self.genome_dir('OTHER', 'OTHER.1')

    def check(self, ok: bool) -> str:
        with contextlib.redirect_stdout(io.StringIO()) as out:
            if ok:
                check_folder_structure(self.fs)
            else:
                with self.assertRaises(SystemExit) as cm:
                    check_folder_structure(self.fs)
                self.assertEqual(cm.exception.code, 1)
        self.assertIn('GOOD.1: OK\n', out.getvalue())  # problems do not stop the check of other genomes
        return out.getvalue()

    def write(self, file: str, content: str):
        with open(f'{self.dir}/{file}', 'w') as f:
            f.write(content)

    def test_consistent(self):
        self.assertIn('Summary: 2 OK, 0 partly checked, 0 with problems', self.check(ok=True))

    def test_wrong_protein(self):
        self.write('annot.faa', '>OTHER.1_000001\nMAK\n>OTHER.1_000002\nMWW\n')
        self.write('ignore', '')  # ignored genomes are checked, too
        out = self.check(ok=False)
        self.assertIn('OTHER.1: PROBLEM', out)
        self.assertIn('annot.faa: locus tags with another sequence than in the GBK: 1 (OTHER.1_000002)', out)

    def test_workers(self):
        """The result does not depend on the number of processes."""
        os.remove(f'{self.dir}/annot.faa')
        dirs = [self.genome_dir('GOOD', 'GOOD.1'), self.dir]
        results = [list(check_genomes(dirs, workers=n)) for n in (1, 2)]
        self.assertEqual(results[0], results[1])
        self.assertEqual([bool(problems) for _, problems, _ in results[0]], [False, True])

    def test_wrong_annotation(self):
        self.write('annot.KG', 'OTHER.1_000009\tK00001\n')
        self.assertIn('annot.KG: locus tags that are not in the GBK: 1 (OTHER.1_000009)', self.check(ok=False))

    def test_missing_files(self):
        for file in ('annot.KG', 'annot.faa', 'annot.gbk'):
            os.remove(f'{self.dir}/{file}')
            self.assertIn(f'{file}: listed in genome.json, but does not exist', self.check(ok=False))

    def test_invalid_json(self):
        self.write('genome.json', '{')
        self.assertIn('could not be checked: JSONDecodeError', self.check(ok=False))

    def test_file_not_listed(self):
        with open(f'{self.dir}/genome.json') as f:
            genome_json = json.load(f)
        genome_json['cds_tool_ffn_file'] = None
        self.write('genome.json', json.dumps(genome_json))
        out = self.check(ok=True)
        self.assertIn('OTHER.1: PARTLY CHECKED\n  not checked: genome.json has no cds_tool_ffn_file', out)

    def test_empty(self):
        os.makedirs(f'{self.tmp}/empty/organisms')
        with self.assertRaisesRegex(SystemExit, 'no genomes found'):
            check_folder_structure(f'{self.tmp}/empty')
