"""Shared test helpers and fixtures."""
import json
import os
import tempfile
import unittest

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio import SeqIO

from arx_tools import __folder_structure_version__

GENOME_ID = 'FAM1079-i1-1.1'


def _write_gbk(path: str, contigs: list[tuple[str, list[str]]]) -> None:
    """Write a minimal GenBank file. contigs: [(contig_id, [locus_tag, ...]), ...]"""
    records = []
    for contig_id, locus_tags in contigs:
        rec = SeqRecord(Seq('ATCGATCGATCG' * 5), id=contig_id, name=contig_id[:16], description='')
        rec.annotations['molecule_type'] = 'DNA'
        for i, lt in enumerate(locus_tags):
            feat = SeqFeature(FeatureLocation(i * 9, i * 9 + 9, strand=1), type='CDS')
            feat.qualifiers['locus_tag'] = [lt]
            rec.features.append(feat)
        records.append(rec)
    with open(path, 'w') as f:
        SeqIO.write(records, f, 'genbank')


def _write_fna(path: str, contigs: list[str]) -> None:
    """Write a minimal FASTA file with given contig IDs (with a description field)."""
    with open(path, 'w') as f:
        for contig_id in contigs:
            f.write(f'>{contig_id} some description\nATCGATCGATCG\n')


def _write_annotation(path: str, rows: list[tuple]) -> None:
    """Write a minimal tab-separated annotation file."""
    with open(path, 'w') as f:
        f.write('# comment\n')
        for row in rows:
            f.write('\t'.join(row) + '\n')


def _setup_v2_genome(genome_dir: str) -> None:
    """
    Populate *genome_dir* with a minimal v2 genome (GBK + FNA + KG annotation)
    and write genome.json.  The directory must already exist.
    """
    gbk_path = os.path.join(genome_dir, f'{GENOME_ID}.gbk')
    fna_path = os.path.join(genome_dir, f'{GENOME_ID}.fna')
    ann_path = os.path.join(genome_dir, f'{GENOME_ID}.KG')

    _write_gbk(gbk_path, [
        ('old_contig_1', ['OLD_00001', 'OLD_00002']),
        ('old_contig_2', ['OLD_00003']),
    ])
    _write_fna(fna_path, ['old_contig_1', 'old_contig_2'])
    _write_annotation(ann_path, [
        ('OLD_00001', 'K00001'),
        ('OLD_00002', 'K00002'),
        ('OLD_00003', 'K00003'),
    ])

    genome_json = {
        'identifier': GENOME_ID,
        'cds_tool_gbk_file': f'{GENOME_ID}.gbk',
        'assembly_fasta_file': f'{GENOME_ID}.fna',
        'custom_annotations': [{'file': f'{GENOME_ID}.KG', 'type': 'KG'}],
    }
    with open(os.path.join(genome_dir, 'genome.json'), 'w') as f:
        json.dump(genome_json, f)


def _write_v2_fs_files(folder_structure_dir: str) -> None:
    """Write the folder-structure-level files from_2_to_3 expects: version.json (v2) and annotations.json."""
    with open(os.path.join(folder_structure_dir, 'version.json'), 'w') as f:
        json.dump({'folder_structure_version': 2}, f)
    with open(os.path.join(folder_structure_dir, 'annotations.json'), 'w') as f:
        json.dump({}, f)


# ── folder structures and importable genomes ──────────────────────────────────

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEST_DATA = f'{ROOT}/test-data'  # real genomes, not part of the repository


def requires_test_data(*names: str):
    """Skip a test if files or folders in test-data/ are missing."""
    missing = [n for n in names if not os.path.exists(f'{TEST_DATA}/{n}')]
    return unittest.skipIf(missing, f'missing in test-data/: {", ".join(missing)}')


class FolderStructureTestCase(unittest.TestCase):
    """Provides an empty folder structure (self.fs) in a temporary directory (self.tmp)."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        self.fs = f'{self.tmp}/folder_structure'
        os.makedirs(f'{self.fs}/organisms')
        with open(f'{self.fs}/version.json', 'w') as f:
            json.dump({'folder_structure_version': __folder_structure_version__}, f)

    def genome_dir(self, organism: str, genome: str) -> str:
        return f'{self.fs}/organisms/{organism}/genomes/{genome}'


def write_import_dir(path: str, contigs: list[tuple[str, list[str]]], strain: str = 'STRAIN', comment: str = None) -> str:
    """
    Write a folder with one GenBank file that import_genome can import without network access: the taxid is in the
    source feature, like in PGAP files. contigs: [(contig_id, [locus_tag, ...]), ...]
    """
    os.makedirs(path)
    records = []
    for contig_id, locus_tags in contigs:
        gene = 'ATGGCTAAATAA'  # MAK*
        rec = SeqRecord(Seq(gene * max(1, len(locus_tags))), id=contig_id, name=contig_id, description='')
        rec.annotations['molecule_type'] = 'DNA'
        if comment:
            rec.annotations['comment'] = comment
            rec.annotations['date'] = '28-DEC-2026'
        rec.features.append(SeqFeature(FeatureLocation(0, len(rec.seq), strand=1), type='source', qualifiers={
            'organism': ['Mycoplasmoides genitalium'], 'strain': [strain], 'db_xref': ['taxon:2097']}))
        for i, locus_tag in enumerate(locus_tags):
            location = FeatureLocation(i * len(gene), (i + 1) * len(gene), strand=1)
            rec.features.append(SeqFeature(location, type='gene', qualifiers={'locus_tag': [locus_tag]}))
            rec.features.append(SeqFeature(location, type='CDS', qualifiers={
                'locus_tag': [locus_tag], 'product': ['test protein'], 'translation': ['MAK']}))
        records.append(rec)
    with open(f'{path}/annot.gbk', 'w') as f:
        SeqIO.write(records, f, 'genbank')
    return path
