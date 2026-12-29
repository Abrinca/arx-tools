# Excerpts of real annotations

Complete contigs, copied without changes from the GenBank file, and their proteins from the `.faa` of the annotation tool.
The comments still describe the whole genome. Used by `tests/test_annotation_tools.py`.

| Folder | Genome | Contigs | Shows |
|---|---|---|---|
| `prokka-1.11` | *Borreliella burgdorferi* B31 (`GCF_000008685.2`) | 1 | ambiguous codons |
| `prokka-1.15.6` | same | 1 | same, German date |
| `bakta-1.0.4` | same | 2 | old comment, cut-off gene without `/pseudo`. Made with an adapted light database: do not trust the product names. |
| `bakta-1.12.2` | same, light database | 2 | cut-off gene with `/pseudo` and a translation |
| `bakta-1.9.4-a` | `SAMEA897817`, full database | 3 | pseudogenes; `GTG` at the end of a contig, translated as `M` |
| `bakta-1.9.4-b` | `SAMEA2445455`, full database | 3 | pseudogene, tRNA pseudogene |
| `pgap` | *Lacticaseibacillus paracasei* FAM 3257 (`GCF_005864195.1`), downloaded from NCBI | 3 | `/pseudo`, ribosomal slippage, cut-off gene |

`bakta-1.9.4-*` come from [BakRep](https://bakrep.computational.bio) (Fenske *et al.* 2024,
[doi:10.1099/mgen.0.001305](https://doi.org/10.1099/mgen.0.001305)).
