"""
What Prokka, Bakta and PGAP write, on excerpts of real files. See docs/annotation-tools.md, which explains the decisions,
and data/annotation_tools/README.md for the origin of the files.
"""
import json
import logging
import os
import shutil
from glob import glob
from importlib import import_module
from unittest import mock

from Bio import SeqIO

from arx_tools import GenBankFile
from arx_tools.genbank_to_fasta import GenBankToFasta, find_untranslated
from helpers import FolderStructureTestCase

DATA = f'{os.path.dirname(os.path.abspath(__file__))}/data/annotation_tools'

# CDS: number of coding genes. bakta_pseudogenes: without /translation, but in the .faa. without_protein: in neither.
# pseudo_with_translation: cut off by the end of the contig. cut_off: position with < or >, with a translation.
EXPECTED = {
    'prokka-1.11': dict(tool='prokka', version='1.11', CDS=6),
    'prokka-1.15.6': dict(tool='prokka', version='1.15.6', CDS=6),
    'bakta-1.0.4': dict(tool='Bakta', version='v1.0.4:v2.0', cut_off=1),
    'bakta-1.9.4-a': dict(tool='Bakta', version='v1.9.4:v5.1full', CDS=9, bakta_pseudogenes=2),
    'bakta-1.9.4-b': dict(tool='Bakta', version='v1.9.4:v5.1full', CDS=4, bakta_pseudogenes=1),
    'bakta-1.12.2': dict(tool='Bakta', version='v1.12.2:v6.0light', cut_off=1, pseudo_with_translation=1),
    'pgap': dict(tool='PGAP', version='6.10', cut_off=1, without_protein=2),
}


def gbk_path(name: str) -> str:
    path, = glob(f'{DATA}/{name}/annot.gb*')
    return path


def read_fasta(path: str) -> list:
    return [(rec.id, str(rec.seq)) for rec in SeqIO.parse(path, 'fasta')]


class TestAnnotationTools(FolderStructureTestCase):
    def setUp(self):
        super().setUp()
        logging.disable(logging.WARNING)
        self.addCleanup(logging.disable, logging.NOTSET)

    def test_coding_genes(self):
        for name, expected in EXPECTED.items():
            with self.subTest(name):
                records = list(SeqIO.parse(gbk_path(name), 'genbank'))
                cds = [f for rec in records for f in rec.features if f.type == 'CDS']
                bakta_pseudogenes, without_protein, missing = find_untranslated(records)
                translated = [f for f in cds if 'translation' in f.qualifiers]
                found = dict(
                    CDS=len(cds), bakta_pseudogenes=len(bakta_pseudogenes), without_protein=len(without_protein),
                    pseudo_with_translation=sum('pseudo' in f.qualifiers for f in translated),
                    cut_off=sum(any(c in str(f.location) for c in '<>') for f in translated))
                self.assertEqual(missing, [])
                self.assertEqual({k: v for k, v in expected.items() if k in found},
                                 {k: v for k, v in found.items() if k in expected or (v and k != 'CDS')})

    def test_same_faa_as_the_annotation_tool(self):
        """PGAP is missing here: its .faa has the IDs of RefSeq proteins."""
        for name in EXPECTED:
            if name == 'pgap':
                continue
            with self.subTest(name):
                out = f'{self.tmp}/{name}.faa'
                GenBankToFasta.convert(gbk_path(name), out, 'faa')
                self.assertEqual(read_fasta(out), read_fasta(f'{DATA}/{name}/annot.faa'))

    def test_pgap(self):
        """Broken genes have no protein. The number of proteins in the header is that of the whole genome."""
        out = f'{self.tmp}/pgap.faa'
        with self.assertRaisesRegex(AssertionError, 'Claims to have'):
            GenBankToFasta.convert(gbk_path('pgap'), out, 'faa')
        GenBankToFasta.convert(gbk_path('pgap'), out, 'faa', strict=False)
        proteins = dict(read_fasta(out))
        pseudo = {f.qualifiers['locus_tag'][0] for rec in SeqIO.parse(gbk_path('pgap'), 'genbank') for f in rec.features
                  if f.type == 'CDS' and 'pseudo' in f.qualifiers}
        self.assertEqual(len(pseudo), 2)
        self.assertFalse(pseudo & proteins.keys())
        self.assertIn('FEZ40_RS02045', proteins)  # ribosomal slippage: the parts overlap by one base

    def test_version(self):
        for name, expected in EXPECTED.items():
            with self.subTest(name), mock.patch.object(GenBankFile, 'taxid', return_value=1):
                _, genome = GenBankFile(gbk_path(name)).metadata()
                self.assertEqual((genome.get('cds_tool'), genome.get('cds_tool_version')), (expected['tool'], expected['version']))

    def test_date(self):
        """Prokka writes the month in the language of the system (here German). Biopython would replace it by 1980."""
        out = f'{self.tmp}/renamed.gbk'
        GenBankFile(gbk_path('prokka-1.15.6')).rename(out, new_locus_tag_prefix='X.1_', update_path=False)
        normalized = f'{self.tmp}/normalized.gbk'
        GenBankFile(out).normalize(normalized, genome_id='X.1')
        for path in (gbk_path('prokka-1.15.6'), out, normalized):
            with self.subTest(path), mock.patch.object(GenBankFile, 'taxid', return_value=1):
                self.assertEqual(GenBankFile(path).metadata()[1]['cds_tool_date'], '2026-12-29')

    def test_unknown_date(self):
        """The tool and version are kept, and no date is invented."""
        with open(gbk_path('prokka-1.15.6')) as f:
            content = f.read()
        for date in ('29-XYZ-2026', '01-JAN-1980'):
            path = f'{self.tmp}/{date}.gbk'
            with open(path, 'w') as f:
                f.write(content.replace('29-DEZ-2026', date))
            with self.subTest(date), mock.patch.object(GenBankFile, 'taxid', return_value=1):
                genome = GenBankFile(path).metadata()[1]
                self.assertEqual((genome['cds_tool'], genome['cds_tool_version'], genome['cds_tool_date']), ('prokka', '1.15.6', None))

    def test_import(self):
        """With the .faa of the annotation tool and without it, the result is the same."""
        for name in EXPECTED:
            if name == 'pgap':
                continue
            proteins = {}
            for i, with_faa in enumerate((True, False)):
                organism = f'{name}-{i}'.replace('.', '-')
                with self.subTest(name, with_faa=with_faa):
                    src = f'{self.tmp}/{organism}'
                    shutil.copytree(f'{DATA}/{name}', src)
                    if not with_faa:
                        os.remove(f'{src}/annot.faa')
                    with open(f'{src}/organism.json', 'w') as f:
                        json.dump({'taxid': 139}, f)
                    import_module('arx_tools.import_genome').import_genome(
                        src, self.fs, organism=organism, genome=f'{organism}.1', rename=True)
                    faa = read_fasta(f'{self.genome_dir(organism, organism + ".1")}/annot.faa')
                    self.assertTrue(all(id.startswith(f'{organism}.1_') for id, _ in faa))
                    proteins[with_faa] = [seq for _, seq in faa]
                    self.assertEqual(proteins[with_faa], [seq for _, seq in read_fasta(f'{DATA}/{name}/annot.faa')])
