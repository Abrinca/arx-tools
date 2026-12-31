import logging
import os
import contextlib
import json
import yaml
import shutil
import tempfile
from collections import Counter
from glob import glob
from textwrap import shorten
from typing import Union
from Bio import SeqIO
from schema import SchemaError

from . import __folder_structure_version__
from .utils import entrez_organism_to_taxid, GenomeFile, merge_json, get_folder_structure_version, WorkingDirectory, split_locus_tag, clean_locus_tag
from .rename_genbank import GenBankFile
from .genbank_to_fasta import find_untranslated
from .rename_gff import GffFile
from .rename_fasta import FastaFile
from .rename_eggnog import EggnogFile
from .parse_busco import parse_busco
from .rename_custom_annotations import CustomAnnotationFile
from .metadata_schemas import \
    organism_json_schema, genome_json_dummy, genome_json_schema, organism_json_dummy


class ImportException(Exception):
    pass


class ImportSettings:
    settings: dict[str:str]
    default_settings = {
        'organism_template': {},
        'genome_template': {},
        'import_actions': [
            {'type': 'copy', 'from': '*', 'to': '{original_path}', 'expected': True},
        ],
        'file_finder': {
            'fna': {'glob': '*.fna', 'expected': False},
            'gbk': {'glob': ['*.gbk', '*.gbff'], 'expected': 1},
            'gff': {'glob': ['*.gff', '*.gff3'], 'expected': False},
            'faa': {'glob': '*.faa', 'expected': False},
            'sqn': {'glob': '*.sqn', 'expected': False},
            'ffn': {'glob': '*.ffn', 'expected': False},
            'eggnog': {'glob': ['*.emapper.annotations', '*.eggnog'], 'expected': False},
            'yaml': {'glob': '*.yaml', 'expected': False},
            'busco': {'glob': '*_busco.txt', 'expected': False},
            'custom_annotations': [
                {'glob': f'*.{anno_type}', 'anno_type': anno_type, 'expected': False}
                for anno_type in ('GC', 'GP', 'EP', 'ED', 'EO', 'EC', 'KG', 'KR', 'GO', 'SL', 'OL')]
        }
    }

    def __init__(self, settings: Union[dict, str] = None):
        if settings is None:
            settings = os.environ.get('ARX_IMPORT_SETTINGS', None)

        if type(settings) is dict:
            pass
        elif type(settings) is str:
            with open(settings) as f:
                settings = json.load(f)
        else:
            settings = {}

        self.settings = self.default_settings | settings  # PEP-584: dict union: overwrite defaults with new settings
        self.settings['file_finder'] = self.default_settings['file_finder'] | settings.get('file_finder', {})

        assert set(self.settings.keys()) == set(self.default_settings.keys()), \
            f'ARX_IMPORT_SETTINGS must contain these JSON keys: {set(self.default_settings.keys())}! ' \
            f'reality: {self.settings.keys()}'

    @staticmethod
    def _format_path(path: str, genome: str, organism: str, src: str = None) -> str:
        if src is None:
            return path.format(
                genome=genome,
                organism=organism,
                assembly=genome.rsplit('.', 1)[0]
            )
        else:
            basename = os.path.basename(src)
            return path.format(
                original_path=src,
                basename=basename,
                suffix=basename.rsplit('.', 1)[-1] if '.' in basename else '',
                genome=genome,
                organism=organism,
                assembly=genome.rsplit('.', 1)[0]
            )

    @staticmethod
    def _copy(src: str, dst: str):
        if os.path.exists(dst):
            logging.warning(f'Overwriting: {src} -> {dst}')
        copy_fn = shutil.copy2 if os.path.isfile(src) else shutil.copytree
        os.makedirs(os.path.dirname(dst), exist_ok=True)  # create parent dir if nonexistent
        copy_fn(src=src, dst=dst)

    @classmethod
    def copy(cls, source_dir: str, target_dir: str, genome: str, organism: str, action: dict):
        from_ = action['from']
        to = action['to']
        expected = action.get('expected', True)

        with WorkingDirectory(source_dir):
            files = glob(from_)
            cls.check_expected(files, expected, from_)
            for src in files:
                rel_dst = cls._format_path(to, genome, organism, src)
                dst = os.path.join(target_dir, rel_dst)
                if os.path.isdir(dst):
                    logging.warning(f'Overwriting directory: {src} >>{action}>> {rel_dst}')
                    shutil.rmtree(dst)
                elif os.path.isfile(dst):
                    logging.warning(f'Overwriting file: {src} >>{action}>> {rel_dst}')
                    os.remove(dst)
                else:
                    logging.info(f'{src} >>{action}>> {rel_dst}')
                cls._copy(src=src, dst=dst)

    @classmethod
    def link(cls, target_dir: str, genome: str, organism: str, action: dict):
        from_ = cls._format_path(action['from'], genome, organism)
        to = cls._format_path(action['to'], genome, organism)
        expected = action.get('expected', True)
        assert type(expected) is bool, f'Failed to execute link action: "expected" must be true or false! {action=}'

        dst = os.path.join(target_dir, to)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        os.symlink(src=from_, dst=dst)
        if expected:
            assert os.path.exists(dst), f'Failed to execute link action: destination {dst=} does not exist! {action=}'

    def execute_actions(self, source_dir: str, target_dir: str, genome: str, organism: str) -> None:
        for action in self.settings['import_actions']:
            action_type = action['type']
            if action_type == 'copy':
                self.copy(source_dir, target_dir, genome, organism, action)
            elif action_type == 'link':
                self.link(target_dir, genome, organism, action)
            else:
                raise AssertionError(f'Could not execute action: type must be "copy". {action=}')

    @staticmethod
    def check_expected(files: [str], expected: Union[None, bool, int], glob_pattern: str):
        if type(expected) is int:
            if len(files) != expected:
                raise ImportException(f'Error: {files=} glob={glob_pattern}\n'
                                      f'Found {len(files)}, not {expected} files!')
        elif expected is True:
            if len(files) == 0:
                raise ImportException(f'Error: Found no files using glob={glob_pattern}!')
        else:
            if expected is not False:
                raise ImportException(f'Error: config is bad. type must be integer or boolean. '
                                      f'{expected=} {type(expected)=}')

    def find_files(self, type_: str, root_dir: str) -> [str]:
        settings = self.settings['file_finder'][type_]
        glob_pattern = settings['glob']
        expected = settings.get('expected', False)

        with WorkingDirectory(root_dir):
            if isinstance(glob_pattern, list):
                files = [f for pattern in glob_pattern for f in glob(pattern)]
            else:
                files = glob(glob_pattern)

        logging.info(f'Found {len(files)} files of type={type_} using glob={glob_pattern}')
        self.check_expected(files, expected, glob_pattern)
        return files

    def find_file(self, type_: str, root_dir: str, as_class=None, expected: bool = True, prefer: str = None) -> Union[str, GenomeFile, None]:
        files = self.find_files(type_, root_dir)

        if len(files) == 1:
            abs_path = os.path.join(root_dir, files[0])
            if as_class is None:
                return abs_path
            else:
                return as_class(abs_path)
        elif len(files) > 1 and prefer is not None:
            preferred = [f for f in files if os.path.splitext(os.path.basename(f))[0] == prefer]
            if len(preferred) == 1:
                ignored = [f for f in files if f != preferred[0]]
                logging.warning(f'Multiple {type_} files found; using {preferred[0]!r}, ignoring: {ignored}')
                abs_path = os.path.join(root_dir, preferred[0])
                return as_class(abs_path) if as_class else abs_path

        if len(files) > 1:
            raise ImportException(f'Found {len(files)} {type_} files, but only one can be used: {", ".join(sorted(files))}')

        if expected:
            raise AssertionError(
                f'Error: found {len(files)} files of {type_=}: {files=}')
        else:
            logging.info(f'Found no {type_} files.')
            return None

    def find_custom_annotations(self, root_dir: str):
        annotations = []

        eggnog_file = self.find_file(type_='eggnog', root_dir=root_dir, as_class=EggnogFile, expected=False)
        if eggnog_file:
            if eggnog_file.is_v3():
                raise ImportException(
                    f'{os.path.basename(eggnog_file.path)}: eggNOG-mapper 3 is not supported yet, please use version 2.')
            annotations.append(eggnog_file)

        with WorkingDirectory(root_dir):
            for custom_annotation in self.settings['file_finder']['custom_annotations']:
                glob_pattern = custom_annotation['glob']
                files = glob(glob_pattern)
                expected = custom_annotation.get('expected', False)
                assert len(files) < 2, f'Found multiple {custom_annotation["anno_type"]}: {files=}'

                if files:
                    annotations.append(CustomAnnotationFile(
                        file=os.path.join(root_dir, files[0]),
                        custom_annotation_type=custom_annotation['anno_type'])
                    )
                if not files and expected:
                    raise ImportException(f'Error: Found no custom-file using glob={glob_pattern}!')
        return annotations


def autodetect_organism_genome(root_dir: str) -> (str, str):
    with WorkingDirectory(root_dir):
        gbks = glob('*.gbk') + glob('*.gbff')
        last_error = None
        for gbk in gbks:
            try:
                strain, locus_tag_prefix = GenBankFile(file=gbk).detect_strain_locus_tag_prefix()
                organism, genome = strain, locus_tag_prefix.rstrip('_')
                logging.info(f'autodetected from gbk: {organism=} {genome=}')
                return organism, genome
            except Exception as e:
                last_error = e
    cause = f': {last_error}' if last_error else ''
    raise AssertionError(
        f'Failed to automatically detect organism and genome name from {gbks}{cause}. '
        f'Please specify the names manually.'
    )


def match_contigs(fna: str, gbk: str) -> dict:
    """
    Match the contigs of an assembly to those of a GenBank file. Names are only trusted if the sequences agree.
    Otherwise, contigs are matched by sequence: Bakta, for example, renames contigs by default.

    :returns: {fna contig ID (with gnl|X| prefix, if any): gbk contig ID}
    :raises ImportException: unless both files contain exactly the same sequences
    """
    fna_contigs = [(rec.id, str(rec.seq).upper()) for rec in SeqIO.parse(fna, 'fasta')]
    gbk_contigs = [(rec.id, str(rec.seq).upper()) for rec in SeqIO.parse(gbk, 'genbank')]
    for file, contigs in ((fna, fna_contigs), (gbk, gbk_contigs)):
        duplicates = _duplicates(id for id, _ in contigs)
        if duplicates:
            raise ImportException(f'{os.path.basename(file)} contains several contigs with the same ID: {_some(duplicates)}')

    # Prokka writes FNA headers as "gnl|X|bare_id" while the GBK LOCUS line is just the bare id
    by_name = {id: id.rsplit('|', 1)[-1] for id, _ in fna_contigs}
    if sorted((by_name[id], seq) for id, seq in fna_contigs) == sorted(gbk_contigs):
        return by_name

    if sorted(seq for _, seq in fna_contigs) != sorted(seq for _, seq in gbk_contigs):
        fna_names, gbk_names = set(by_name.values()), {id for id, _ in gbk_contigs}
        gbk_seqs = dict(gbk_contigs)
        raise ImportException(
            f'FNA and GBK do not contain the same contigs.\n'
            f'  FNA only: {_some(fna_names - gbk_names)}\n'
            f'  GBK only: {_some(gbk_names - fna_names)}\n'
            f'  Same ID, different sequence: '
            f'{_some(by_name[id] for id, seq in fna_contigs if gbk_seqs.get(by_name[id], seq) != seq)}'
        )

    # contigs with identical sequences are interchangeable: pair them in file order
    gbk_ids = {}
    for id, seq in gbk_contigs:
        gbk_ids.setdefault(seq, []).append(id)
    matched = {id: gbk_ids[seq].pop(0) for id, seq in fna_contigs}
    logging.warning(f'FNA and GBK use different contig IDs. Matched by sequence (FNA: GBK): {matched}')
    return matched


def _duplicates(ids) -> set:
    return {id for id, n in Counter(ids).items() if n > 1}


def _some(ids, n: int = 5) -> str:
    ids = sorted(ids)
    return f'{len(ids)}' + (f' ({", ".join(ids[:n])}{", ..." if len(ids) > n else ""})' if ids else '')


def rename_all(root_dir: str, gbk: GenBankFile, files: [GenomeFile], new_prefix: str, old_prefix: str = None):
    if not old_prefix:
        old_prefix = gbk.detect_locus_tag_prefix()

    assert new_prefix != old_prefix, \
        f'old and new locus_tag_prefix are the same! {old_prefix=} {new_prefix=}'

    kwargs = dict(new_locus_tag_prefix=new_prefix, old_locus_tag_prefix=old_prefix, update_path=False)

    with tempfile.TemporaryDirectory() as rename_tempdir, WorkingDirectory(root_dir):
        for file in files:
            temp_file = os.path.join(rename_tempdir, 'tempfile')
            file.rename(out=temp_file, **kwargs)
            os.remove(file.path)
            os.rename(src=temp_file, dst=file.path)


def load_yaml_metadata(submol_yaml: str) -> (dict, dict):
    organism_yaml, genome_yaml = {}, {}
    with open(submol_yaml) as f:
        submol_yaml = yaml.safe_load(f)

    if 'organism' in submol_yaml and 'genus_species' in submol_yaml['organism']:
        organism_yaml['taxid'] = entrez_organism_to_taxid(submol_yaml['organism']['genus_species'])

    if 'biosample' in submol_yaml:
        genome_yaml['biosample_accession'] = submol_yaml['biosample']
    if 'bioproject' in submol_yaml:
        genome_yaml['bioproject_accession'] = submol_yaml['bioproject']

    if 'publications' in submol_yaml and len(submol_yaml['publications']):
        genome_yaml['literature_references'] = [{
            'url': f"https://pubmed.ncbi.nlm.nih.gov/{p['publication']['pmid']}/",
            'name': shorten(p['publication']['title'], width=30)}
            for p in submol_yaml['publications']
        ]

    return organism_yaml, genome_yaml


def load_cog_metadata(custom_annotations: [GenomeFile]) -> dict:
    for file in custom_annotations:
        if type(file) is EggnogFile:
            try:
                cog = file.cog_categories()
                return {'COG': cog}
            except AssertionError as e:
                logging.info(f'Failed to extract COG information from {file.path}. {str(e)}')
                pass
    return {}  # not eggnog file


def add_files_to_json(genome_json: dict, files: dict, custom_annotations, root_dir: str) -> dict:
    def relname(key):
        file = files[key]
        return None if file is None else os.path.relpath(file.path, root_dir)

    genome_json['cds_tool_faa_file'] = relname('faa')
    genome_json['cds_tool_ffn_file'] = relname('ffn')
    genome_json['cds_tool_gbk_file'] = relname('gbk')
    genome_json['cds_tool_gff_file'] = relname('gff')
    genome_json['cds_tool_sqn_file'] = relname('sqn')
    genome_json['assembly_fasta_file'] = relname('fna')
    genome_json['custom_annotations'] = [
        {'date': ca.date_str(), 'file': os.path.relpath(ca.path, root_dir), 'type': ca.custom_annotation_type}
        for ca in custom_annotations
    ]
    return genome_json

def gather_metadata(import_settings: ImportSettings, root_dir: str, files: [GenomeFile],
                    custom_annotations: [GenomeFile], organism_dir: str, import_dir: str,
                    organism: str, genome: str):
    '''
    Load metadata from:
      - pgap_submol.yaml
      - *.gbk
      - *_busco.txt
      - organism.json and genome.json
    :return:
    '''

    # start with dummy jsons
    organism_json = organism_json_dummy.copy()
    genome_json = genome_json_dummy.copy()

    # add import_settings
    organism_json.update(import_settings.settings['organism_template'])
    genome_json.update(import_settings.settings['genome_template'])

    # add pgap_submol.yaml
    try:
        organism_yaml, genome_yaml = load_yaml_metadata(import_settings.find_file(type_='yaml', root_dir=root_dir))
        organism_json.update(organism_yaml)
        genome_json.update(genome_yaml)
    except AssertionError as e:
        yaml_files = import_settings.find_files('yaml', root_dir)
        logging.log(logging.WARNING if yaml_files else logging.INFO, f'Failed to load metadata from yaml: {e}')

    # add *.gbk
    organism_gbk, genome_gbk = files['gbk'].metadata()
    organism_json.update(organism_gbk)
    genome_json.update(genome_gbk)

    # add _busco.txt
    busco_file = import_settings.find_file(type_='busco', root_dir=root_dir, expected=False)
    if busco_file is not None:
        try:
            genome_json['BUSCO'] = parse_busco(busco_file)
        except Exception as e:
            raise ImportException(f'Failed to read the BUSCO file {os.path.basename(busco_file)}: {e}') from e

    # add COG from eggnog
    genome_json.update(load_cog_metadata(custom_annotations))

    # add organism.json from folder structure
    organism_json = merge_json(organism_json, os.path.join(organism_dir, 'organism.json'))

    # add organism.json / genome.json from import_dir
    organism_json = merge_json(organism_json, os.path.join(import_dir, 'organism.json'))
    genome_json = merge_json(genome_json, os.path.join(import_dir, 'genome.json'))
    genome_json.pop('contig_format', None)  # input-only config, not stored in output

    # add elementary identifiers
    organism_json['name'] = organism
    organism_json['representative'] = genome
    genome_json['identifier'] = genome

    # add files
    genome_json = add_files_to_json(genome_json, files, custom_annotations, root_dir)

    # validate metadata files
    try:
        organism_json_schema.validate(organism_json)
    except SchemaError as e:
        logging.warning(f'FAILED TO CREATE A VALID organism.json! {str(e)}')
        raise e

    try:
        genome_json_schema.validate(genome_json)
    except SchemaError as e:
        logging.warning(f'FAILED TO CREATE A VALID genome.json! {str(e)}')
        raise e

    return organism_json, genome_json


def check_files_(genome_id: str, locus_tag_prefix: str, files: dict, custom_annotations: [GenomeFile],
                 contig_format: str = '_scf{n}') -> None:
    files['gbk'].validate_contig_ids(genome_id=genome_id, contig_format=contig_format)
    files['gbk'].validate_locus_tags(locus_tag_prefix=locus_tag_prefix)
    if files['fna'] is not None:
        files['fna'].validate_contig_ids(genome_id=genome_id, contig_format=contig_format)
    files['gff'].validate_locus_tags(locus_tag_prefix=locus_tag_prefix)
    files['faa'].validate_locus_tags(locus_tag_prefix=locus_tag_prefix)
    files['ffn'].validate_locus_tags(locus_tag_prefix=locus_tag_prefix)
    for ca in custom_annotations:
        ca.validate_locus_tags(locus_tag_prefix=locus_tag_prefix)
    check_consistency(files, custom_annotations)


RNA_TYPES = ('tRNA', 'rRNA', 'tmRNA', 'ncRNA')


def find_genes_without_locus_tag(records: list) -> (list, list):
    """
    Arx identifies genes by their locus tag: genes without one would be lost.

    :returns: positions of coding genes, and of RNA genes
    """
    def positions(types: tuple) -> list:
        return [f'{rec.id}:{int(feature.location.start) + 1}..{int(feature.location.end)}'
                for rec in records for feature in rec.features
                if feature.type in types and not feature.qualifiers.get('locus_tag')]

    return positions(('CDS',)), positions(RNA_TYPES)


def find_duplicate_names(records: list) -> (set, set):
    """
    Find names that are used for several contigs or genes in a GenBank file.

    The features of one gene (gene, CDS, transcripts, ...) share a locus tag. It is a duplicate if there are several gene
    features, or if the features do not overlap. (Not all tools write gene features.)

    :returns: contig IDs, locus tags
    """
    genes = {}  # {locus tag: [(is gene feature, contig index, start, end, strand), ...]}
    for i, rec in enumerate(records):
        for feature in rec.features:
            if feature.type in ('gene', 'CDS', *RNA_TYPES):
                location = feature.location
                for locus_tag in feature.qualifiers.get('locus_tag', []):
                    genes.setdefault(locus_tag, []).append(
                        (feature.type == 'gene', i, int(location.start), int(location.end), location.strand))

    def is_duplicate(features: list) -> bool:
        if sum(is_gene for is_gene, *_ in features) > 1:
            return True
        (_, contig, start, end, strand), *others = sorted(features, key=lambda f: not f[0])  # gene feature first
        return any(c != contig or s >= end or e <= start or (strand and st and st != strand) for _, c, s, e, st in others)

    return _duplicates(rec.id for rec in records), {tag for tag, features in genes.items() if is_duplicate(features)}


def check_gbk_complete(file: str) -> None:
    """Ensure that the last contig is complete. If the file was cut off, --rename would write a valid file without the rest."""
    is_complete = False
    with open(file) as f:
        for line in f:
            if line.startswith('LOCUS'):
                is_complete = False
            elif line.startswith('//'):
                is_complete = True
    if not is_complete:
        raise ImportException(f'{os.path.basename(file)} is incomplete: the last contig does not end with "//". '
                              f'The file was probably cut off, e.g. by an interrupted download or a full disk.')


def check_gbk_names(records: list, file: str) -> None:
    """Ensure that all genes have a locus tag, and that the names of contigs and genes are unique."""
    duplicate_contigs, duplicate_genes = find_duplicate_names(records)
    coding, rna = find_genes_without_locus_tag(records)
    n_genes = sum(1 for rec in records for feature in rec.features if feature.qualifiers.get('locus_tag'))
    problems = [f'{problem}: {_some(ids)}' for problem, ids in (
        ('several contigs with the same ID', duplicate_contigs),
        ('several genes with the same locus tag', duplicate_genes),
        ('coding genes without a locus tag', coding),
    ) if ids]
    if not n_genes:
        problems.append('no genes with a locus tag')
    if problems:
        raise ImportException(f'{os.path.basename(file)} cannot be used:\n  ' + '\n  '.join(problems))
    if rna:
        logging.warning(f'{os.path.basename(file)}: RNA genes without a locus tag will be missing in Arx: {_some(rna)}')


def check_consistency(files: dict, custom_annotations: [GenomeFile]) -> None:
    """
    Ensure that all files describe the same genome as the GenBank file: the same contigs, and the same gene behind each
    locus tag. The names alone do not show this, e.g. if the genes in one of the files are numbered differently.

    Only the files that are passed are checked; 'gbk' is required.
    """
    problems = []

    def check(file: GenomeFile, problem: str, ids) -> None:
        ids = set(ids)
        if ids:
            problems.append(f'{os.path.basename(file.path)}: {problem}: {_some(ids)}')

    contigs, locus_tags, proteins, genes = {}, set(), {}, {}
    records = list(SeqIO.parse(files['gbk'].path, 'genbank'))
    for rec in records:
        contigs[rec.id] = str(rec.seq).upper()
        for feature in rec.features:
            for locus_tag in feature.qualifiers.get('locus_tag', []):
                locus_tags.add(locus_tag)
                # the ffn may contain the sequence of any feature of the gene, e.g. of the mRNA
                genes.setdefault(locus_tag, set()).add(str(feature.extract(rec.seq)).upper())
                if feature.type == 'CDS' and 'translation' in feature.qualifiers:
                    # eukaryotic genes can have several transcripts
                    proteins.setdefault(locus_tag, set()).add(feature.qualifiers['translation'][0].upper().rstrip('*'))
    try:
        check_gbk_names(records, files['gbk'].path)
    except ImportException as e:
        problems.append(str(e))

    def read_fasta(file: GenomeFile) -> dict:
        records = [(clean_locus_tag(rec.id), str(rec.seq).upper()) for rec in SeqIO.parse(file.path, 'fasta')]
        check(file, 'IDs that occur more than once', _duplicates(id for id, _ in records))
        return dict(records)

    if 'fna' in files:
        fna = read_fasta(files['fna'])
        check(files['fna'], 'contigs that are not in the GBK', fna.keys() - contigs.keys())
        check(files['fna'], 'contigs of the GBK are missing', contigs.keys() - fna.keys())
        check(files['fna'], 'contigs with another sequence than in the GBK',
              (id for id in fna.keys() & contigs.keys() if fna[id] != contigs[id]))

    for type_, sequences in (('faa', proteins), ('ffn', genes)):
        if type_ not in files:
            continue
        file = files[type_]
        found = read_fasta(file)
        check(file, 'locus tags that are not in the GBK', found.keys() - locus_tags)
        check(file, 'protein-coding genes of the GBK are missing', proteins.keys() - found.keys())
        if type_ == 'faa':
            bakta_pseudogenes, _, untranslated = find_untranslated(records)
            check(file, 'coding genes without a protein, neither here nor in the GBK', set(untranslated) - found.keys())
            check(file, "proteins of Bakta's pseudogenes are missing", bakta_pseudogenes.keys() - found.keys())
        check(file, 'locus tags with another sequence than in the GBK',
              (id for id in found.keys() & sequences.keys() if found[id].rstrip('*') not in sequences[id]))

    for ca in custom_annotations:
        with open(ca.path) as f:
            ids = {clean_locus_tag(line.split('\t', 1)[0].strip()) for line in f if line.strip() and not line.startswith('#')}
        check(ca, 'locus tags that are not in the GBK', ids - locus_tags)

    if problems:
        raise ImportException('The files do not belong together:\n  ' + '\n  '.join(problems))


def import_genome(
        import_dir: str,
        folder_structure_dir: str = None,
        organism: str = None,
        genome: str = None,
        rename: bool = False,
        check_files: bool = True,
        import_settings: str = None,
        pause: bool = False
):
    """
    Easily import files into OpenGenomeBrowser folder structure.

    :param import_dir: Folder with files to import. Required: a GenBank file (.gbk or .gbff). Optional: [.fna, .faa, .ffn, .sqn, custom-annotation-files]; .fna, .faa and .ffn are generated from the GenBank file if missing, the .gff always.
    :param folder_structure_dir: Path to the root of the OpenGenomeBrowser folder structure. (Must contain 'organisms' folder.)
    :param organism: Name of the organism.
    :param genome: Identifier of the genome. Must start with organism. May be identical to organism.
    :param rename: Locus tag prefixes must match the genome identifier. If this is not the case, this script can automatically rename relevant files.
    :param check_files: If true, check if locus tag prefixes match genome identifier.
    :param import_settings: Path to import settings file. Alternatively, set the environment variable ARX_IMPORT_SETTINGS.
    :param pause: Wait after import_actions / before file_finder
    """
    import_dir = os.path.abspath(import_dir)

    if folder_structure_dir is None:
        if 'FOLDER_STRUCTURE' not in os.environ:
            raise SystemExit(
                'Error: folder_structure_dir is not set.\n'
                'Use --folder_structure_dir=<path> or set the FOLDER_STRUCTURE environment variable.'
            )
        folder_structure_dir = os.environ['FOLDER_STRUCTURE']

    folder_structure_dir = os.path.abspath(folder_structure_dir)

    organisms_dir = f'{folder_structure_dir}/organisms'
    if not os.path.isdir(organisms_dir):
        raise SystemExit(f'Error: organisms directory does not exist: {organisms_dir}')

    current_folder_structure_version = get_folder_structure_version(folder_structure_dir)
    if current_folder_structure_version != __folder_structure_version__:
        raise SystemExit(
            f'Error: folder structure version mismatch.\n'
            f'Current version: {current_folder_structure_version}, expected: {__folder_structure_version__}\n'
            f'Run update_folder_structure to upgrade.'
        )

    if not os.path.isdir(import_dir):
        raise SystemExit(f'Error: import directory does not exist: {import_dir}')

    # Read optional contig_format from import_dir/genome.json before any processing.
    contig_format = '_scf{n}'
    _import_gj_path = os.path.join(import_dir, 'genome.json')
    if os.path.isfile(_import_gj_path):
        with open(_import_gj_path) as _f:
            _import_gj = json.load(_f)
        if 'contig_format' in _import_gj:
            contig_format = _import_gj['contig_format']

    import_settings = ImportSettings(import_settings)

    if organism is None or genome is None:
        _organism, _genome = autodetect_organism_genome(import_dir)
        if organism is None:
            organism = _organism
        if genome is None:
            genome = _genome

    # genome names can consist of integers -.-
    organism, genome = str(organism), str(genome)

    if not genome.startswith(organism):
        raise ImportException(
            f'Genome identifier ({genome!r}) must start with organism name ({organism!r}). '
            f'Consider using {organism!r}_{genome!r} instead.'
        )

    organism_dir = os.path.join(organisms_dir, organism)
    genome_dir = os.path.join(organism_dir, 'genomes', genome)
    if os.path.exists(genome_dir):
        raise SystemExit(f'Error: genome {organism}:{genome} is already imported: {genome_dir}')

    with tempfile.TemporaryDirectory() as work_dir:
        import_settings.execute_actions(import_dir, work_dir, genome, organism)

        if pause:
            print(f'Files are prepared here: {work_dir} Press enter to continue with import. Press Ctrl+C to abort.')
            input()

        gbk: GenBankFile = import_settings.find_file('gbk', root_dir=work_dir, as_class=GenBankFile)
        check_gbk_complete(gbk.path)
        base = os.path.splitext(os.path.basename(gbk.path))[0]

        if rename:
            logging.info('Normalizing locus tags and contig IDs.')

            # check this first: genes with the same name would get the same new name
            check_gbk_names(list(SeqIO.parse(gbk.path, 'genbank')), gbk.path)

            # If an fna is already present, match contigs by content (not position) so the
            # canonical numbering follows GBK order and the fna gets renamed to match.
            _pre_fna = import_settings.find_file('fna', root_dir=work_dir, as_class=FastaFile, expected=False, prefer=base)
            if _pre_fna is not None:
                gbk_contig_ids = gbk.get_contig_ids()
                fna_to_gbk = match_contigs(fna=_pre_fna.path, gbk=gbk.path)
                # canonical IDs numbered by GBK order (consistent with the no-fna path)
                contig_id_map = {
                    gbk_id: f'{genome}{contig_format.format(n=i + 1)}'
                    for i, gbk_id in enumerate(gbk_contig_ids)
                }
                tmp_fna = _pre_fna.path + '.renaming'
                _pre_fna.rename_contig_ids(out=tmp_fna, new_ids=[contig_id_map[fna_to_gbk[i]] for i in _pre_fna.get_contig_ids()], update_path=False)
                os.replace(tmp_fna, _pre_fna.path)
                canonical_ids = [contig_id_map[i] for i in gbk_contig_ids]
            else:
                canonical_ids = None  # normalize generates them from contig_format

            tmp_path = gbk.path + '.normalizing'
            contig_map, lt_map = gbk.normalize(out=tmp_path, genome_id=genome, contig_ids=canonical_ids, contig_format=contig_format)
            os.replace(tmp_path, gbk.path)

            # After normalization, rename provided gff/faa/ffn in-place using the exact locus tag map.
            # contig_map keys are bare GBK contig IDs; GffFile.rename_by_map strips gnl|X| prefix before lookup.
            _annotation_tool = gbk.detect_annotation_tool()
            # Files can be in subfolders, depending on the import settings.
            def files_to_rename(type_: str, pattern: str) -> [str]:
                with WorkingDirectory(work_dir):
                    return sorted({os.path.normpath(f) for f in import_settings.find_files(type_, work_dir) + glob(pattern)})

            with WorkingDirectory(work_dir):
                for _gff_name in files_to_rename('gff', '*.gff'):
                    _gff = GffFile(os.path.join(work_dir, _gff_name))
                    _tmp = _gff.path + '.renaming'
                    _gff.rename_by_map(out=_tmp, lt_map=lt_map, contig_id_map=contig_map, update_path=False)
                    os.replace(_tmp, _gff.path)
                    logging.info(f'Renamed locus tags and contig IDs in provided GFF: {_gff_name}')
                # Bakta writes ncRNA features (riboswitches etc.) to the FFN with its own random
                # prefix, but without locus_tag in the GBK — so they're absent from lt_map.
                # When we detect Bakta, pass old_locus_tag_prefix so rename_by_map skips only
                # foreign-prefix entries; entries that share the old CDS prefix but aren't in
                # lt_map still raise (real data error).
                _ffn_old_prefix = (
                    split_locus_tag(next(iter(lt_map)))[0]
                    if _annotation_tool == 'bakta' and lt_map
                    else None
                )
                for _type, _label, _old_prefix in (
                    ('faa', 'FAA', None),
                    ('ffn', 'FFN', _ffn_old_prefix),
                ):
                    for _fasta_name in files_to_rename(_type, f'*.{_type}'):
                        _fasta = FastaFile(os.path.join(work_dir, _fasta_name))
                        _tmp = _fasta.path + '.renaming'
                        _fasta.rename_by_map(out=_tmp, lt_map=lt_map, update_path=False, old_locus_tag_prefix=_old_prefix)
                        os.replace(_tmp, _fasta.path)
                        logging.info(f'Renamed locus tags in provided {_label}: {_fasta_name}')

            # Rename custom annotations (eggnog, .GC, etc.) using the exact locus tag map.
            for _ca in import_settings.find_custom_annotations(work_dir):
                tmp_ca = _ca.path + '.renaming'
                _ca.rename_by_map(out=tmp_ca, lt_map=lt_map, update_path=False)
                shutil.copystat(_ca.path, tmp_ca)  # genome.json contains the date of the file
                os.replace(tmp_ca, _ca.path)
                logging.info(f'Renamed locus tags in custom annotation: {_ca.path}')

        fna = import_settings.find_file('fna', root_dir=work_dir, as_class=FastaFile, expected=False, prefer=base)
        if fna is None:
            logging.info('Generating .fna from .gbk.')
            fna_path = os.path.join(work_dir, base + '.fna')
            gbk.create_fna(fna=fna_path)
            fna = FastaFile(fna_path)

        logging.info('Generating .arx.gff from .gbk.')
        gff_path = os.path.join(work_dir, base + '.arx.gff')
        gbk.create_gff(gff=gff_path)
        gff = GffFile(gff_path)

        ffn = import_settings.find_file('ffn', root_dir=work_dir, as_class=FastaFile, expected=False, prefer=base)
        if ffn is None:
            logging.info('Generating .ffn from .gbk.')
            ffn_path = os.path.join(work_dir, base + '.ffn')
            gbk.create_ffn(ffn=ffn_path)
            ffn = FastaFile(ffn_path)

        faa = import_settings.find_file('faa', root_dir=work_dir, as_class=FastaFile, expected=False, prefer=base)
        if faa is None:
            logging.info('Generating .faa from .gbk.')
            faa_path = os.path.join(work_dir, base + '.faa')
            gbk.create_faa(faa=faa_path)
            faa = FastaFile(faa_path)

        sqn: GenomeFile = import_settings.find_file(
            'sqn', root_dir=work_dir, as_class=GenomeFile, expected=False)

        files = dict(fna=fna, gbk=gbk, ffn=ffn, faa=faa, gff=gff, sqn=sqn)

        custom_annotations = import_settings.find_custom_annotations(work_dir)

        organism_json, genome_json = gather_metadata(
            import_settings,
            root_dir=work_dir,
            files=files,
            custom_annotations=custom_annotations,
            organism_dir=organism_dir,
            import_dir=import_dir,
            organism=organism,
            genome=genome
        )

        if check_files:
            check_files_(genome_id=genome, locus_tag_prefix=f'{genome}_', files=files, custom_annotations=custom_annotations, contig_format=contig_format)

        # final movement
        genomes_dir = os.path.dirname(genome_dir)
        os.makedirs(genomes_dir, exist_ok=True)
        try:
            os.mkdir(genome_dir)
        except FileExistsError:  # imported by someone else since the check above: do not touch it
            raise SystemExit(f'Error: genome {organism}:{genome} is already imported: {genome_dir}')
        tmp_organism_json = os.path.join(organism_dir, f'.organism.json.{genome}')
        try:
            mode = os.stat(genome_dir).st_mode
            shutil.copytree(src=work_dir, dst=genome_dir, symlinks=True, dirs_exist_ok=True)
            os.chmod(genome_dir, mode)  # copytree also copies the permissions of the temporary folder: only its owner
            with open(os.path.join(genome_dir, 'genome.json'), 'w') as f:
                json.dump(genome_json, f, indent=4)
            # last step, all or nothing
            with open(tmp_organism_json, 'w') as f:
                json.dump(organism_json, f, indent=4)
            os.replace(tmp_organism_json, os.path.join(organism_dir, 'organism.json'))
        except BaseException:
            # do not leave an incomplete genome behind, but only remove what belongs to this import
            shutil.rmtree(genome_dir, ignore_errors=True)
            with contextlib.suppress(OSError):
                os.remove(tmp_organism_json)
            with contextlib.suppress(OSError):  # rmdir only removes empty folders
                os.rmdir(genomes_dir)
                os.rmdir(organism_dir)
            raise


def main():
    from .utils import run_cli

    run_cli(import_genome)


if __name__ == '__main__':
    main()
