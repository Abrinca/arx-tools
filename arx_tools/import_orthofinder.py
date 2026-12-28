import os
import pandas as pd
from Bio import SeqIO
from collections import Counter
from .utils import clean_locus_tag


def _get_gene_id_to_name_dict(strain, fasta_dir, file_endings):
    fasta_file_path = os.path.join(fasta_dir, f'{strain}.{file_endings}')
    if not os.path.isfile(fasta_file_path):
        raise FileNotFoundError(f'{file_endings} file "{fasta_file_path}" is missing!')

    with open(fasta_file_path) as f:
        genes = list(SeqIO.parse(f, 'fasta'))
    # Only some tools, e.g. PGAP, add the species to all genes. Otherwise, brackets belong to the name: 'GMP synthase [glutamine-hydrolyzing]'
    has_species = sum(gene.description.endswith(']') for gene in genes) > len(genes) / 2

    def extract_description(gene):
        description_parts = gene.description.split(' ', maxsplit=1)
        if len(description_parts) < 2:
            raise ValueError(
                f'Failed to extract description for strain={strain}:\n'
                f'gene.id={gene.id}\n'
                f'gene.description={gene.description}\n'
                f'description_parts={description_parts}'
            )
        description = description_parts[1]
        if has_species and description.endswith(']'):
            # remove species description
            return description.rsplit(' [', maxsplit=1)[0]
        else:
            return description

    return {clean_locus_tag(gene.id): extract_description(gene) for gene in genes}


def _majority_vote(row):
    """ Get gene names set per HOG and count them. Disregards names with eAED in description,
    typically useless maker annotations"""

    all_names = [name for cell in row for name in cell if "eAED" not in name]
    if len(all_names) == 0:
        all_names = ["NO DESCRIPTION"]  # if all names contain "eAED", all_names is an empty list

    names_to_count = Counter(all_names)

    return names_to_count.most_common(1)[0][0], str(
        names_to_count)  # return best gene name and gene name occurrences as string


def _load_gene_names(gene_names_df: pd.DataFrame, fasta_dir: str, file_endings: str):
    strains = gene_names_df.columns

    for strain in strains:
        gene_id_to_name = _get_gene_id_to_name_dict(strain, fasta_dir, file_endings)
        missing = [id for ids in gene_names_df[strain] for id in ids if id not in gene_id_to_name]
        if missing:
            raise ValueError(
                f'{len(missing)} genes of {strain} are in the OrthoFinder results but not in '
                f'{os.path.join(fasta_dir, f"{strain}.{file_endings}")}: '
                f'{", ".join(missing[:5])}{", ..." if len(missing) > 5 else ""}\n'
                f'The FASTA files must be the ones OrthoFinder was run on.'
            )
        gene_names_df[strain] = gene_names_df[strain].apply(lambda ids: [gene_id_to_name[id] for id in ids])

    majority_df = pd.DataFrame(index=gene_names_df.index)
    majority_df[['Best Gene Name', 'Gene Name Occurrences']] = gene_names_df.apply(
        lambda row: pd.Series(_majority_vote(row)), axis=1
    )
    return majority_df


def load_og(og_tsv: str, fasta_dir: str, file_endings: str):
    if not os.path.isfile(og_tsv):
        raise FileNotFoundError(f'og_tsv does not exist: "{og_tsv}"')

    # read "Orthogroups.tsv"
    gene_ids_df = pd.read_csv(og_tsv, sep='\t', dtype=str)
    gene_ids_df = gene_ids_df.set_index('Orthogroup')
    gene_ids_df = gene_ids_df.map(
        lambda x: [] if pd.isnull(x) else [clean_locus_tag(locus_tag) for locus_tag in x.split(', ')])

    majority_df = _load_gene_names(gene_ids_df.copy(), fasta_dir, file_endings)
    return gene_ids_df, majority_df


def load_hog(n0_tsv: str, fasta_dir: str, file_endings: str):
    if not os.path.isfile(n0_tsv):
        raise FileNotFoundError(f'n0_tsv does not exist: "{n0_tsv}"')

    # read "N0.tsv" and drop extra columns
    gene_ids_df = pd.read_csv(n0_tsv, sep='\t', dtype=str)
    gene_ids_df = gene_ids_df.set_index('HOG')
    gene_ids_df = gene_ids_df.drop(columns=['OG', 'Gene Tree Parent Clade'])
    gene_ids_df = gene_ids_df.map(
        lambda x: [] if pd.isnull(x) else [clean_locus_tag(locus_tag) for locus_tag in x.split(', ')])

    majority_df = _load_gene_names(gene_ids_df.copy(), fasta_dir, file_endings)
    return gene_ids_df, majority_df


def save_orthogroup_to_gene_ids(out_file: str, gene_ids_df: pd.DataFrame):
    """
    Writes the following file (no header):

    N0.HOG0000000   gene_1, gene_2
    N0.HOG0000001   gene_3, gene_4, gene_5
    ...
    """
    with open(out_file, 'w') as f:
        for orthogroup, row in gene_ids_df.iterrows():
            gene_ids = [gene_id for gene_ids_for_strain in row for gene_id in gene_ids_for_strain]
            f.write(f'{orthogroup}\t{", ".join(gene_ids)}\n')


def save_orthogroup_to_best_name(out_file: str, majority_df: pd.DataFrame):
    """
    Writes the following file (no header):

    N0.HOG0000000	amino acid ABC transporter ATP-binding protein
    N0.HOG0000001	ATP-binding cassette domain-containing protein
    ...
    """

    majority_df.drop(
        columns=['Gene Name Occurrences']
    ).to_csv(
        path_or_buf=out_file,
        sep='\t',
        header=False
    )


def save_majority_df(out_file: str, majority_df: pd.DataFrame):
    """
    Writes the following file:

    HOG Best Gene Name  Gene Name Occurrences
    N0.HOG0000000   amino acid ABC transporter Counter({'amino acid ABC transporter': 43})
    ...
    """
    majority_df.to_csv(path_or_buf=out_file, sep='\t')


def majority_dict(majority_df: pd.DataFrame):
    return {
        orthogroup: majority_name
        for orthogroup, majority_name
        in majority_df['Best Gene Name'].items()
    }


def import_orthofinder(
        folder_structure_dir: str = None,
        fasta_dir: str = None,
        out_annotations: str = None,
        out_descriptions: str = None,
        which: str = 'hog'
):
    """
    Creates two files:
      - folder_structure/orthologs/orthologs.tsv
      - folder_structure/annotation-descriptions/OL.tsv

    :param folder_structure_dir: Path to the root of the OpenGenomeBrowser folder structure. (Must contain 'organisms' folder.)
    :param fasta_dir: Path to the OrthoFinder FASTA dir
    :param out_annotations: Path to output annotation file (maps OG -> genes)
    :param out_descriptions: Path to output descriptions file (maps OG -> description)
    :param which: either 'hog' for N0.tsv or 'og' for 'Orthogroups.tsv
    """
    if folder_structure_dir is None:
        if 'FOLDER_STRUCTURE' not in os.environ:
            raise SystemExit(
                'Error: folder_structure_dir is not set.\n'
                'Use --folder_structure_dir=<path> or set the FOLDER_STRUCTURE environment variable.'
            )
        folder_structure_dir = os.environ['FOLDER_STRUCTURE']

    if fasta_dir is None:
        fasta_dir = os.path.join(folder_structure_dir, 'OrthoFinder', 'fastas')

    if out_descriptions is None:
        out_descriptions = os.path.join(folder_structure_dir, 'annotation-descriptions', 'OL.tsv')

    if out_annotations is None:
        out_annotations = os.path.join(folder_structure_dir, 'orthologs', 'orthologs.tsv')

    if not os.path.isdir(fasta_dir):
        raise SystemExit(f'Error: directory does not exist: {fasta_dir}')

    orthofinder_dir = os.path.join(fasta_dir, 'OrthoFinder')
    if not os.path.isdir(orthofinder_dir):
        raise SystemExit(f'Error: no OrthoFinder directory found in {fasta_dir}. Run OrthoFinder first.')

    for file in (out_descriptions, out_annotations):
        if os.path.isfile(file):
            raise SystemExit(f'Error: output file already exists: {file}')

    results_dir_content = os.listdir(orthofinder_dir)
    if len(results_dir_content) != 1:
        raise SystemExit(f'Error: {orthofinder_dir} must contain exactly one results directory, found: {results_dir_content}')
    results_dir = results_dir_content[0]

    results_path = os.path.join(orthofinder_dir, results_dir)

    og_tsv = os.path.join(results_path, 'Orthogroups', 'Orthogroups.tsv')
    hog_tsv = os.path.join(results_path, 'Phylogenetic_Hierarchical_Orthogroups', 'N0.tsv')

    file_endings = 'faa'

    if which == 'hog':
        if not os.path.isfile(hog_tsv):
            raise SystemExit(f'Error: could not find {hog_tsv}')
        gene_ids_df, majority_df = load_hog(n0_tsv=hog_tsv, fasta_dir=fasta_dir, file_endings=file_endings)
    elif which == 'og':
        if not os.path.isfile(og_tsv):
            raise SystemExit(f'Error: could not find {og_tsv}')
        gene_ids_df, majority_df = load_og(og_tsv=og_tsv, fasta_dir=fasta_dir, file_endings=file_endings)
    else:
        raise SystemExit(f"Error: 'which' must be 'og' or 'hog', got: {which!r}")

    save_orthogroup_to_gene_ids(out_annotations, gene_ids_df)
    save_orthogroup_to_best_name(out_descriptions, majority_df)

    print(f'Successfully generated {out_annotations} and {out_descriptions}')


def main():
    from .utils import run_cli

    run_cli(import_orthofinder)


if __name__ == '__main__':
    main()
