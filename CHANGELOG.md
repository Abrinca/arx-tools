# Changelog

## 1.2.1

- `import_genome` accepts annotations from eggNOG-mapper 1 again. It stopped with `list.index(x): x not in list`.
- Imported genome folders have the usual permissions. Before, only the user who ran the import could read them.

## 1.2.0

This release finds problems that used to go unnoticed. Imports that worked before can now stop with an error: the message says
what is wrong, and nothing is imported.

### Before upgrading

- **Python 3.14 or later is required.** pandas 3 is supported, so `"pandas<3"` is no longer needed.
- **Check genomes imported with 1.1.0 to 1.1.2:** `check_folder_structure --folder_structure_dir=/path/to/folder_structure`
  finds genomes whose files do not belong together, e.g. because of the first problem in [Wrong data](#wrong-data).
  It changes nothing. Import such genomes again from the original files.

### Input that is now refused

`import_genome` stops if:

- the assembly, genes, proteins or annotations do not match the GenBank file
- a normal coding gene has no protein, or the `.faa` lacks proteins
- coding genes have no locus tag, or there are no genes at all
- the GenBank file was cut off, i.e. does not end with `//`
- names of contigs or genes are not unique, or Arx would not accept the name of a contig
- there are several files of the same type, e.g. two `.gbk`
- the number of genes or proteins differs from what PGAP states. Before, this was only checked for numbers below 1,000.
- the BUSCO file cannot be read
- the annotations are from eggNOG-mapper 3. Its support was incomplete and never tested on real files. Use version 2.

### Wrong data

- `--rename` did not rename `.faa`, `.ffn` and `.gff` files that import settings put into subfolders. Proteins could end up under
  the ID of another gene (since 1.1.0).
- `--rename` cut contig names in the LOCUS lines of GenBank files to 16 characters, so that they could all be the same (since 1.1.0). The names in the VERSION lines, which Arx uses, were complete.
  `check_folder_structure` does not report this.
- Circular contigs could become linear and vice versa with `--rename`, if the LOCUS line was incomplete and the name of the contig
  contained the word `linear` or `circular`. Incomplete LOCUS lines no longer stop the renaming of contigs.
- The proteins of Bakta's pseudogenes were missing if only the GenBank file was imported. They are now the same as in Bakta's
  `.faa`. If this is not certain, the import stops and asks for the `.faa`.
- The date of Prokka annotations became 1980-01-01 if the month was written in German, e.g. `29-DEZ-2026`. Unknown dates are now
  left empty. To find affected genomes, search `genome.json` files for `1980-01-01`.
- GFF files: genes that consist of several parts, incomplete genes and features without a locus tag are now written correctly.
- Genes without a product are kept in `.faa` and `.ffn` files.
- `import_orthofinder` keeps brackets that belong to the name of a gene.

### New

- `check_folder_structure` compares the files of each genome with its GenBank file.
- Files from Bakta 1.0 to 1.2 can be imported. An unknown format of Bakta's comment no longer stops the import.
- If contigs have different names in the assembly and the GenBank file, e.g. because Bakta renamed them, they are matched by sequence.
- [docs/annotation-tools.md](docs/annotation-tools.md) describes how Prokka, Bakta and PGAP differ, and how we treat it.

### Other fixes

- A failed import removes its incomplete genome, but never one that someone else imported.
- Command line: genome names such as `117.10` and flags such as `--rename=false` are read correctly. Before, they became `117.1`
  and *true*.
- Bakta files with an organism name that includes the strain: the species is looked up if NCBI does not know the strain.
- `download_ncbi_genome` uses HTTPS and no longer hangs. It warns if it downloads the RefSeq version (`GCF_`) of a requested `GCA_`.
- `update_folder_structure` reports unreadable `genome.json` files and never overwrites a backup.
- `folder_looper`: `--what=genomes` listed organisms and vice versa. Folders with a `.ignore` file are skipped.
- `init_orthofinder` uses the full name of the image, so that podman does not have to ask.
