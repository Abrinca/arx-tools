# Arx Tools

A set of scripts that helps to import genome data into the Arx folder structure.

## Quick Start

```bash
# Install
pip install arx-tools

# Initialize folder structure
export FOLDER_STRUCTURE=/path/to/folder_structure
init_folder_structure

# Import genome data
import_genome --import_dir=/path/to/genome/data --organism STRAIN --genome STRAIN.1
```

## Check a folder structure

Check that the assembly, proteins, genes and annotations of each genome match its GenBank file. Nothing is changed.

```bash
check_folder_structure --folder_structure_dir=/path/to/folder_structure
```

## Documentation

📖 **Documentation:** [docs.abrinca.com/tools](https://docs.abrinca.com/tools/)

How Prokka, Bakta and PGAP differ, and how we treat it: [docs/annotation-tools.md](docs/annotation-tools.md)

What changed in each version: [CHANGELOG.md](CHANGELOG.md)

## Help

All scripts have built-in help functions:

```bash
import_genome --help
```

## Requirements

- Python 3.14 or higher
