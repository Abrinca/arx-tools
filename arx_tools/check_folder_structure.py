import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

from .folder_looper import FolderLooper
from .import_genome import check_consistency, ImportException
from .utils import GenomeFile

_FILES = {
    'gbk': 'cds_tool_gbk_file',
    'fna': 'assembly_fasta_file',
    'faa': 'cds_tool_faa_file',
    'ffn': 'cds_tool_ffn_file',
}


def check_genome(genome_dir: str) -> (list, list):
    """
    Check that the files of an imported genome describe the same contigs and genes.

    :returns: problems, and the parts that could not be checked because genome.json does not list the file
    """
    try:
        with open(os.path.join(genome_dir, 'genome.json')) as f:
            genome_json = json.load(f)
        files, custom_annotations, problems, unchecked = {}, [], [], []

        def add(file: str, add_fn) -> None:
            path = os.path.join(genome_dir, file)
            if os.path.isfile(path):
                add_fn(GenomeFile(path))
            else:
                problems.append(f'{file}: listed in genome.json, but does not exist')

        for type_, key in _FILES.items():
            if genome_json.get(key):
                add(genome_json[key], lambda file: files.update({type_: file}))
            else:
                unchecked.append(f'genome.json has no {key}')
        for annotation in genome_json.get('custom_annotations', []):
            add(annotation['file'], custom_annotations.append)

        if 'gbk' not in files:
            return problems + ['nothing could be compared without the GBK'], unchecked
        try:
            check_consistency(files, custom_annotations)
        except ImportException as e:
            problems.append(str(e))
        return problems, unchecked
    except Exception as e:  # report unreadable genomes, but check the others, too
        return [f'could not be checked: {type(e).__name__}: {e}'], []


def check_genomes(genome_dirs: [str], workers: int = None, mp_context=None):
    """
    Run check_genome on many genomes, in parallel.

    :param workers: number of processes. Default: one per CPU
    :param mp_context: multiprocessing context, if the default start method does not suit the calling program
    :returns: generator, yields (genome_dir, problems, unchecked) in the order of genome_dirs
    """
    genome_dirs = list(genome_dirs)
    workers = min(os.cpu_count() or 1 if workers is None else workers, len(genome_dirs))
    if workers <= 1:
        for genome_dir in genome_dirs:
            yield genome_dir, *check_genome(genome_dir)
        return
    # unlike multiprocessing.Pool, this raises an error if a worker is killed, e.g. for lack of memory
    with ProcessPoolExecutor(workers, mp_context=mp_context) as executor:
        for genome_dir, (problems, unchecked) in zip(genome_dirs, executor.map(check_genome, genome_dirs)):
            yield genome_dir, problems, unchecked


def check_folder_structure(folder_structure_dir: str = None, workers: int = None) -> None:
    """
    Check that the files of each genome belong together: the assembly, proteins, genes and custom annotations are
    compared with the GenBank file. GFF files are not checked. Nothing is changed. Ignored genomes are checked, too.

    The exit code is 1 if there are problems.

    :param folder_structure_dir: Path to the folder structure. Alternatively, set the environment variable FOLDER_STRUCTURE.
    :param workers: Number of genomes to check in parallel. Default: one per CPU.
    """
    folder_structure_dir = folder_structure_dir or os.environ.get('FOLDER_STRUCTURE')
    if not folder_structure_dir:
        raise SystemExit('Error: specify --folder_structure_dir or set the environment variable FOLDER_STRUCTURE')

    consistent = partial = bad = 0
    genomes = FolderLooper(folder_structure_dir).genomes(skip_ignored=False, sanity_check=False)
    for genome_dir, problems, unchecked in check_genomes((genome.path for genome in genomes), workers=workers):
        if problems:
            bad += 1
            status = 'PROBLEM'
        elif unchecked:
            partial += 1
            status = 'PARTLY CHECKED'
        else:
            consistent += 1
            status = 'OK'
        print(f'{os.path.basename(genome_dir)}: {status}', flush=True)
        for problem in problems:
            print('  ' + problem.replace('\n', '\n  '))
        for reason in unchecked:
            print(f'  not checked: {reason}')

    print(f'\nSummary: {consistent} OK, {partial} partly checked, {bad} with problems')
    if not consistent + partial + bad:
        raise SystemExit(f'Error: no genomes found in {folder_structure_dir}')
    if bad:
        sys.exit(1)


def main():
    from .utils import run_cli

    run_cli(check_folder_structure)


if __name__ == '__main__':
    main()
