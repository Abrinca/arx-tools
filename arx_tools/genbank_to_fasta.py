import io
import os
import logging
from typing import Optional

from Bio import SeqIO, SeqRecord, SeqFeature
from Bio.Data import CodonTable


def translate_like_bakta(feature: SeqFeature.SeqFeature, seq) -> set:
    """
    Translate a CDS like Bakta, i.e. like Pyrodigal: codons with ambiguous bases are X, and the first amino acid is M,
    unless the start of the gene is cut off by the end of the contig.

    :returns: the possible translations. Usually one, but two if a gene begins with e.g. GTG at the very end of a contig:
        depending on the version, Bakta regards it as complete (M) or as cut off (V), and the GenBank file does not
        reliably show which.
    :raises ValueError: if the CDS cannot be translated like this
    """
    qualifiers = feature.qualifiers
    if 'transl_except' in qualifiers:
        raise ValueError('has a translation exception')
    nt = str(feature.extract(seq)).upper()
    if len(nt) < 6 or len(nt) % 3 or qualifiers.get('codon_start', ['1']) != ['1']:
        raise ValueError('does not consist of whole codons')

    table = CodonTable.unambiguous_dna_by_id[int(qualifiers.get('transl_table', ['11'])[0])]
    codons = [nt[i:i + 3] for i in range(0, len(nt), 3)]
    protein = ['*' if codon in table.stop_codons else table.forward_table.get(codon, 'X') for codon in codons]
    if protein[-1] == '*':
        protein.pop()
    if '*' in protein:
        raise ValueError('has an internal stop codon')

    # '<' does not show whether the start is cut off: Bakta also uses it for pseudogenes. But Pyrodigal only regards genes
    # as cut off if less than one codon is left until the end of the contig.
    first = feature.location.parts[0]
    bases_before = len(seq) - int(first.end) if first.strand == -1 else int(first.start)
    is_start, may_be_cut_off = codons[0] in table.start_codons, bases_before < 3
    if not is_start and not may_be_cut_off:
        raise ValueError('does not begin with a start codon')
    rest = ''.join(protein[1:])
    return {aa + rest for aa, possible in (('M', is_start), (protein[0], may_be_cut_off)) if possible}


def find_untranslated(records: list) -> (dict, list, list):
    """
    Find coding genes without /translation.

    - Bakta (since 1.5) writes the proteins of pseudogenes (/pseudogene) to the .faa, but not to the GenBank file.
    - Others, e.g. PGAP, have no protein for incomplete genes and pseudogenes (/pseudo or /pseudogene).
    - All other coding genes should have a translation.

    :returns: {locus tag: (feature, sequence of the contig)} of Bakta's pseudogenes; locus tags of genes that have no
        protein; locus tags of genes whose translation is missing
    """
    is_bakta = any('Bakta' in rec.annotations.get('comment', '') for rec in records)
    cds = [(feature.qualifiers['locus_tag'][0], feature, rec.seq) for rec in records for feature in rec.features
           if feature.type == 'CDS' and feature.qualifiers.get('locus_tag')]
    translated = {locus_tag for locus_tag, feature, _ in cds if 'translation' in feature.qualifiers}
    bakta_pseudogenes, without_protein, missing = {}, {}, {}
    for locus_tag, feature, seq in cds:
        if locus_tag in translated:
            continue
        if is_bakta and 'pseudogene' in feature.qualifiers:
            bakta_pseudogenes[locus_tag] = feature, seq
        elif 'pseudo' in feature.qualifiers or 'pseudogene' in feature.qualifiers:
            without_protein[locus_tag] = None
        else:
            missing[locus_tag] = None
    return bakta_pseudogenes, list(without_protein), list(missing)

class GenBankToFasta:
    @classmethod
    def create_fna(cls, gbk: str, out: str):
        """Extract contig sequences from a GenBank file into a FASTA file."""
        with open(gbk) as gbk_f, open(out, 'w') as out_f:
            for rec in SeqIO.parse(gbk_f, 'genbank'):
                out_f.write(f'>{rec.id}\n{str(rec.seq)}\n')

    @classmethod
    def create_gff(cls, gbk: str, out: str):
        """Generate a GFF3 file with gene/CDS hierarchy from a GenBank file."""
        from BCBio import GFF as _GFF

        _CDS_CHILDREN = {'sig_peptide', 'signal_peptide_region_of_CDS'}
        _NO_ID_TYPES = {'source', 'remark'}

        records = list(SeqIO.parse(gbk, 'genbank'))

        for rec in records:
            gene_id_by_lt: dict[str, str] = {}
            cds_id_by_lt: dict[str, str] = {}
            child_counters: dict[str, int] = {}
            used_ids: set[str] = set()

            def unique_id(lt: str, type_: str) -> str:
                """The locus tag, or, if another feature of the gene has it already, e.g. {locus tag}_CDS"""
                id, n = lt, 1
                while id in used_ids:
                    id = f'{lt}_{type_}' + (f'_{n}' if n > 1 else '')
                    n += 1
                used_ids.add(id)
                return id

            for feat in rec.features:
                lt = feat.qualifiers.get('locus_tag', [None])[0]
                if feat.type == 'gene' and lt:
                    gid = f'{lt}_gene'
                    feat.qualifiers['ID'] = [gid]
                    gene_id_by_lt[lt] = gid

            for feat in rec.features:
                if feat.type in ('gene', *_NO_ID_TYPES):
                    continue
                lt = feat.qualifiers.get('locus_tag', [None])[0]

                if 'product' in feat.qualifiers and 'Name' not in feat.qualifiers:
                    feat.qualifiers['Name'] = feat.qualifiers['product'][:1]

                if feat.type in _CDS_CHILDREN and lt:
                    child_counters[lt] = child_counters.get(lt, 0) + 1
                    feat.qualifiers['ID'] = [f'{lt}_{feat.type}_{child_counters[lt]}']
                    if lt in cds_id_by_lt:
                        feat.qualifiers['Parent'] = [cds_id_by_lt[lt]]
                elif lt and lt in gene_id_by_lt:
                    feat.qualifiers['ID'] = [unique_id(lt, feat.type)]
                    feat.qualifiers['Parent'] = [gene_id_by_lt[lt]]
                    if feat.type == 'CDS':
                        cds_id_by_lt[lt] = feat.qualifiers['ID'][0]
                else:
                    if lt:
                        feat.qualifiers['ID'] = [unique_id(lt, feat.type)]
                    else:
                        id = f'{rec.id}_{feat.type}_{int(feat.location.start) + 1}'
                        feat.qualifiers['ID'] = [unique_id(id, feat.type)]

            rec.features = [part for feat in rec.features for part in cls._split_parts(feat)]

        with open(out, 'w') as f:
            _GFF.write(records, f)

    @staticmethod
    def _split_parts(feature) -> list:
        """
        GFF3 has one line per part of a feature, e.g. per exon, with the same ID. Without this, a gene that spans the
        origin of a circular contig would cover the whole contig.

        GenBank positions of incomplete genes, e.g. <1, are not valid in GFF3: these features get partial=true, like in
        the files of NCBI.
        """
        result = []
        # bases until the next codon starts; the parts are in the order of translation
        phase = int(feature.qualifiers.get('codon_start', ['1'])[0]) - 1
        is_partial = any(not isinstance(position, SeqFeature.ExactPosition)
                         for part in feature.location.parts for position in (part.start, part.end))
        for part in feature.location.parts:
            if part.ref:
                logging.warning(f'GFF: left out a part of {feature.type} {feature.qualifiers.get("locus_tag", [""])[0]} '
                                f'that is on another record: {part}')
                continue
            qualifiers = dict(feature.qualifiers)
            if is_partial:
                qualifiers['partial'] = ['true']
            if feature.type == 'CDS':
                qualifiers['phase'] = [str(phase)]
                phase = (phase - len(part)) % 3
            start, end = int(part.start), int(part.end)
            if start == end:  # between two bases, e.g. 10^11: GFF3 gives the base before
                start = max(0, start - 1)
                end = start + 1
            location = SeqFeature.FeatureLocation(start, end, part.strand)
            result.append(SeqFeature.SeqFeature(location, type=feature.type, qualifiers=qualifiers))
        return result

    @classmethod
    def restore_proteins(cls, gbk: str) -> dict:
        """
        Get the proteins that belong into the .faa, but have no /translation: the pseudogenes of Bakta.

        They are translated from the DNA. To be safe, the same method must reproduce all other proteins of the file.

        :returns: {locus tag: protein}
        :raises ValueError: if proteins would be missing or uncertain
        """
        def error(problem: str, locus_tags) -> ValueError:
            locus_tags = list(locus_tags)
            return ValueError(
                f'Cannot create a .faa from {os.path.basename(gbk)}: {problem}: {", ".join(locus_tags[:5])}'
                f'{", ..." if len(locus_tags) > 5 else ""} ({len(locus_tags)} in total). '
                f'Provide the .faa file of the annotation tool.')

        records = list(SeqIO.parse(gbk, 'genbank'))
        bakta_pseudogenes, without_protein, missing = find_untranslated(records)
        if missing:
            raise error('coding genes without /translation', missing)
        if without_protein:
            logging.warning(f'{os.path.basename(gbk)}: {len(without_protein)} incomplete genes or pseudogenes have no '
                            f'protein, and will not be in the .faa.')
        if not bakta_pseudogenes:
            return {}

        different = []
        for rec in records:
            for feature in rec.features:
                if feature.type == 'CDS' and 'translation' in feature.qualifiers and 'transl_except' not in feature.qualifiers:
                    try:
                        same = feature.qualifiers['translation'][0] in translate_like_bakta(feature, rec.seq)
                    except ValueError:
                        same = False
                    if not same:
                        different.append(feature.qualifiers.get('locus_tag', ['?'])[0])
        if different:
            raise error('the pseudogenes have no /translation, and translating the DNA is not reliable, because it gives '
                        'other proteins than Bakta for some genes', different)

        proteins = {}
        for locus_tag, (feature, seq) in bakta_pseudogenes.items():
            try:
                candidates = translate_like_bakta(feature, seq)
                if len(candidates) > 1:
                    raise ValueError('it is not certain whether its start is cut off by the end of the contig')
                proteins[locus_tag], = candidates
            except ValueError as e:
                raise error(f'a pseudogene has no /translation, and {e}', [locus_tag])
        logging.warning(f'{os.path.basename(gbk)}: Bakta does not write the proteins of pseudogenes to the GenBank file. '
                        f'{len(proteins)} were translated from the DNA.')
        return proteins

    @classmethod
    def convert(cls, gbk: str, out: str, format: str, strict: bool = True):
        """
        Convert GenBank (gbk) file into protein FASTA (faa) or nucleotide FASTA (ffn)

        :param gbk: path to input GenBank file
        :param out: path to output file
        :param format: faa for protein FASTA, ffn for nucleotide FASTA
        """
        if os.path.isfile(out):
            raise SystemExit(f'Error: output file already exists: {out}')
        if format not in ('faa', 'ffn'):
            raise SystemExit(f'Error: format must be faa or ffn, got: {format!r}')

        lines = list(cls._short_fasta_generator(gbk=gbk, format=format, strict=strict))  # do not leave a partial file
        with open(out, 'w') as f:
            f.writelines(lines)

    @classmethod
    def _short_fasta_generator(cls, gbk: str, format: str, strict: bool):
        """
        Generator that turns gbk-file into standard nucleotide FASTA-format.

        The nucleotide sequence is interrupted by newlines every 50 bp.
        """

        fasta = list(cls._long_fasta_generator(gbk=gbk, format=format, strict=strict))
        fasta = '\n'.join(fasta)
        fasta = io.StringIO(fasta)
        for seq in SeqIO.parse(fasta, "fasta"):
            yield seq.format("fasta")

    @classmethod
    def _long_fasta_generator(cls, gbk: str, format: str, strict: bool):
        """
        Generator that turns gbk-file into long-form nucleotide FASTA-format.

        The nucleotide sequence is not interrupted by newlines.
        """

        if format == 'faa':
            expected_entries = cls._get_total_proteins(gbk=gbk)
            expected_type = 'proteins'
            restored = cls.restore_proteins(gbk)

            def parse_feature(feature: SeqFeature):
                locus_tag = feature.qualifiers.get('locus_tag', [None])[0]
                sequence = feature.qualifiers.get('translation', [None])[0]
                if feature.type == 'CDS' and sequence is None:
                    sequence = restored.get(locus_tag)
                if locus_tag is not None and sequence is not None:
                    gene_product = feature.qualifiers.get('product', [''])[0]
                    return locus_tag, gene_product, sequence
                else:
                    return None, None, None

        elif format == 'ffn':
            expected_entries = cls._get_total_genes(gbk=gbk)
            expected_type = 'genes'

            def parse_feature(feature: SeqFeature):
                if 'locus_tag' in feature.qualifiers and ('product' in feature.qualifiers or feature.type == 'CDS'):
                    locus_tag = feature.qualifiers['locus_tag'][0]
                    gene_product = feature.qualifiers.get('product', [''])[0]
                    sequence = str(feature.location.extract(rec).seq)
                    return locus_tag, gene_product, sequence
                else:
                    return None, None, None

        else:
            raise AssertionError(f'Format must be either faa or ffn! {format=}')

        locus_tags = set()
        duplicated_locus_tags = set()
        with open(gbk) as f:
            for rec in SeqIO.parse(f, "genbank"):
                for feature in rec.features:
                    locus_tag, gene_product, sequence = parse_feature(feature=feature)
                    if locus_tag is None:
                        continue

                    # check if locus_tag is unique
                    if locus_tag in locus_tags:
                        duplicated_locus_tags.add(locus_tag)
                        continue  # Fix for more complicated genomes such as Saccharomyces cerevisiae S288C

                    locus_tags.add(locus_tag)

                    yield f'>{locus_tag} {gene_product}'.rstrip() + f'\n{sequence}'

        if len(duplicated_locus_tags) > 0:
            logging.warning(f"GenBank is strange: {len(duplicated_locus_tags)} duplicated locus tags! "
                            f"Here's some: {list(duplicated_locus_tags)[:10]}")

        if expected_entries is not None and expected_entries != len(locus_tags):
            msg = f'GenBank is strange: Claims to have {expected_entries} {expected_type}, but only has {len(locus_tags)} unique locus_tags!'
            if strict:
                raise AssertionError(msg)
            else:
                logging.warning(msg)

    @classmethod
    def _get_total_genes(cls, gbk: str) -> Optional[int]:
        rec, feature = cls._get_first_gbk_rec_feature(gbk=gbk)
        try:
            return int(rec.annotations['structured_comment']['Genome-Annotation-Data']['Genes (total)'].replace(',', ''))  # 2,965
        except Exception:
            return None

    @classmethod
    def _get_total_proteins(cls, gbk: str) -> Optional[int]:
        rec, feature = cls._get_first_gbk_rec_feature(gbk=gbk)
        try:
            return int(rec.annotations['structured_comment']['Genome-Annotation-Data']['CDSs (with protein)'].replace(',', ''))  # 2,965
        except Exception:
            return None

    @classmethod
    def _get_first_gbk_rec_feature(cls, gbk: str) -> (SeqRecord, SeqFeature):
        with open(gbk) as f:
            for rec in SeqIO.parse(f, "genbank"):
                for feature in rec.features:
                    return rec, feature
        raise AssertionError(f'Failed to get rec and feature from {gbk=}')


def main():
    from .utils import run_cli

    run_cli(GenBankToFasta.convert)


if __name__ == '__main__':
    main()
