# Prokka, Bakta and PGAP: what they write, and how arx-tools and Arx treat it

Annotation tools use the same file formats, but not in the same way, and their output changes between versions.
This document records what we observed, and what we decided. Please update it, and add a test, when you find something new.

- **Tests:** `tests/test_annotation_tools.py`, on excerpts of real files in `tests/data/annotation_tools/`.
- **Principle:** respect the decisions of the annotation tool. Never lose or invent data silently: if the input is unclear,
  stop with an error or print a warning.

## Overview

| | Prokka | Bakta | PGAP |
|---|---|---|---|
| Versions checked | 1.11, 1.13, 1.14.5, 1.14.6, 1.15.6 | 1.0 to 1.12 (14 versions) | 3.2 to 6.11, from NCBI and local runs |
| `gene` features | no (default settings) | yes | yes |
| Gene cut off by the end of a contig | not reported | reported, see below | `<` or `>`, with `/translation` |
| Broken gene | not reported | `/pseudogene` | `/pseudo`, no `/translation` |
| Codon with an ambiguous base | `X`, or the amino acid if it is certain (`GTN` = `V`) | always `X` | `X`, or the amino acid if it is certain |
| Contig names | kept | replaced by `contig_1`, ... (default settings) | kept |
| Tool version | comment: `prokka 1.15.6` | comment, format changed in 1.3 | structured comment: `Annotation Software revision` |

## Bakta

### Coding genes

| | GenBank file | `.faa` |
|---|---|---|
| Normal gene | `/translation` | yes |
| Cut off, before 1.10 | `<` or `>`, `/translation` | yes |
| Cut off, since 1.10 | `<` or `>`, `/translation`, **`/pseudo`**, note `(5' truncated)`, `(3' truncated)` or `(partial)` | yes |
| Pseudogene, since 1.5 | `<` or `>`, `/pseudogene="unitary"` or `"unprocessed"`, **no `/translation`** | **yes** |

- `/pseudo` does **not** mean pseudogene here. This is deliberate, see [pull request 333](https://github.com/oschwengers/bakta/pull/333).
  Such genes can be complete: a gene that starts at position 1 also counts as cut off
  ([issue 404](https://github.com/oschwengers/bakta/issues/404)).
- Before 1.10, `/pseudo` was only used for tRNA pseudogenes. They have `/pseudogene="unknown"` since then (from the source code).
- The proteins of pseudogenes are only in the `.faa`. We do not know whether this is intended.
- Pseudogenes are only searched with the full database, not with the light one. Files made with the light database do not show
  the behavior above.

### How Bakta translates

- An ambiguous codon is `X`, even if the amino acid is certain.
- The first amino acid of a complete gene is `M`, also for `GTG` and `TTG`.
- If a gene starts less than 3 bases from the end of the contig, its start may be cut off. Then, the first codon is translated
  literally, e.g. `GTG` = `V`. Depending on the version of Pyrodigal and on exceptions in Bakta, it can also be `M`.
  The GenBank file does not reliably show which.
- `<` does not show whether the start is cut off, because pseudogenes have it, too.

### Other

- Comment before 1.3: `Annotated with Bakta (v1.0.4): https://...` and `Database (v2.0): https://...`.
  Since 1.3: `Software: v1.8.2` and `Database: v5.0, Full`.
- Since 1.10, the `.ffn` contains a few features with another, random locus tag prefix, e.g. regulatory regions
  ([issue 447](https://github.com/oschwengers/bakta/issues/447)). They have no locus tag in the GenBank file.
- With `--strain`, the organism is e.g. `Vibrio cholerae X1`. NCBI does not know most strains.

## PGAP

- `/pseudo` marks all broken genes: incomplete, frameshifted or with an internal stop codon. PGAP calls them "Pseudo Genes" in its
  comment. They have a CDS, but no `/translation`.
- A gene that is cut off by the end of a contig is *not* `/pseudo` if it has a protein.
- The structured comment states the number of genes and proteins of the whole genome, with a comma: `2,965`.
- Files from NCBI have the locus tags of RefSeq (`MG_RS00005`), and older ones in `/old_locus_tag` (`MG_001`).
- The `.faa` of NCBI contains the IDs of RefSeq proteins (`WP_...`) instead of locus tags.
- With ribosomal slippage, the parts of a CDS can overlap: `join(2569..3089,3089..3356)`.

## Prokka

- The month in the LOCUS line is written in the language of the system: `29-DEZ-2026`. Biopython does not understand this,
  and writes `01-JAN-1980` instead.
- Very long contig names can move the end of the LOCUS line to the next line.

## Decisions in arx-tools

| Situation | Decision | Reason |
|---|---|---|
| No `.faa`, a normal gene has no `/translation` | error | The protein would be missing without notice. |
| No `.faa`, Bakta pseudogenes | Translate them like Bakta, with a warning. | Same result as the `.faa` of Bakta. |
| ... but the same method does not reproduce all other proteins of the file | error, ask for the `.faa` | Then, the pseudogenes could be wrong, too. |
| ... or a pseudogene has two possible first amino acids, an internal stop codon or a translation exception | error, ask for the `.faa` | We would have to guess. |
| No `.faa`, `/pseudo` or `/pseudogene` of other tools without `/translation` | no protein, with a warning | The tool decided that there is none. |
| `.faa` provided, but proteins are missing | error | The files do not belong together. |
| PGAP states another number of genes or proteins than there are | error | The file is incomplete. |
| Coding gene without a locus tag | error | Arx could not show it. |
| Month in German | is understood | |
| Date unknown, or `01-JAN-1980` | no date, with a warning | A wrong date is worse than none. |
| Unknown format of the comment | import without the version, with a warning | The genes are not affected. |
| Unknown strain in the organism name | use the TaxID of the species | |

Before a folder structure is upgraded, the same checks run if the `.faa` has to be created again.

**How well this was tested:** the `.faa` created from the GenBank file was identical to that of Bakta for 109 files with 354,765
proteins, including 952 pseudogenes. 51 of them were made with the full database (Bakta 1.9.4). For newer versions, no files
with pseudogenes were available: the behavior is known from the source code (1.12.2).

## Decisions in Arx

- **Proteins come from the `.faa` file only.** Arx does not translate DNA: it would invent proteins for some pseudogenes.
- **A gene "has a protein" if it is in the `.faa`.** This is independent of whether it is a pseudogene: it can be both.
- **Pseudogenes are imported.** They are part of the genome, and a missing gene would look like a real absence. Without a protein,
  they are not in protein BLAST and not in OrthoFinder: "no ortholog" can also mean "pseudogene".

| In the GenBank file | Label in Arx |
|---|---|
| `/pseudogene` | `GC:pseudo-gene` |
| `/pseudo` with `/translation`, or with Bakta's note about the cut-off end | `GC:truncated-gene` |
| `/pseudo` otherwise, e.g. PGAP | `GC:pseudo-gene` |
