import os
import tempfile
from unittest import TestCase
from arx_tools.import_orthofinder import import_orthofinder, load_og, majority_dict

FASTAS = {
    'A': '>A_1 kinase [Foo bar]\nMAA\n>A_2 lyase [Foo bar]\nMAA\n>A_3 kinase-like [Foo bar]\nMAA\n',
    'B': '>gnl|X|B_1 kinase [Foo bar]\nMAA\n',
    'C': '>C_1 unassigned [Foo bar]\nMAA\n',  # no gene in any orthogroup: column is entirely empty
}
OG_TSV = (
    'Orthogroup\tA\tB\tC\n'
    'OG0\tA_1, A_3\tgnl|X|B_1\t\n'
    'OG1\tA_2\t\t\n'
)
HOG_TSV = (
    'HOG\tOG\tGene Tree Parent Clade\tA\tB\tC\n'
    'N0.HOG0\tOG0\tn0\tA_1, A_3\tgnl|X|B_1\t\n'
    'N0.HOG1\tOG1\tn0\tA_2\t\t\n'
)


def _write(path: str, content: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(content)


def _read(path: str) -> str:
    with open(path) as f:
        return f.read()


class Test(TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = tmp.name
        self.fasta_dir = f'{self.root}/OrthoFinder/fastas'
        results = f'{self.fasta_dir}/OrthoFinder/Results_Jan01'
        self.og_tsv = f'{results}/Orthogroups/Orthogroups.tsv'
        for strain, fasta in FASTAS.items():
            _write(f'{self.fasta_dir}/{strain}.faa', fasta)
        _write(self.og_tsv, OG_TSV)
        _write(f'{results}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv', HOG_TSV)
        os.makedirs(f'{self.root}/orthologs')
        os.makedirs(f'{self.root}/annotation-descriptions')

    def _check(self, which: str, prefix: str):
        import_orthofinder(folder_structure_dir=self.root, which=which)
        self.assertEqual(_read(f'{self.root}/orthologs/orthologs.tsv'),
                         f'{prefix}0\tA_1, A_3, B_1\n{prefix}1\tA_2\n')
        self.assertEqual(_read(f'{self.root}/annotation-descriptions/OL.tsv'),
                         f'{prefix}0\tkinase\n{prefix}1\tlyase\n')

    def test_import_orthofinder_hog(self):
        self._check('hog', 'N0.HOG')

    def test_import_orthofinder_og(self):
        self._check('og', 'OG')

    def test_majority_dict(self):
        _, majority_df = load_og(self.og_tsv, fasta_dir=self.fasta_dir, file_endings='faa')
        self.assertEqual(majority_dict(majority_df), {'OG0': 'kinase', 'OG1': 'lyase'})

    def test_missing_gene(self):
        """Genes that are not in the FASTA file mean that the files do not belong together."""
        _write(f'{self.fasta_dir}/A.faa', '>A_1 kinase [Foo bar]\nMAA\n')
        with self.assertRaisesRegex(ValueError, '2 genes of A .*A_3, A_2'):
            import_orthofinder(folder_structure_dir=self.root, which='og')
        self.assertFalse(os.path.exists(f'{self.root}/orthologs/orthologs.tsv'))
