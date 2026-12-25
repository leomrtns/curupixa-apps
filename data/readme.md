# OMA data

Use [alignments.tsv](alignments.tsv) to find a family and [genomes.tsv](genomes.tsv) to translate the first five characters of a sequence identifier. The [data guide](../docs/README.md) explains the columns, sources and examples.

| Directory | Paired amino-acid and 3Di alignments | 3Di only |
| --- | ---: | ---: |
| [enterobacterales_oma](enterobacterales_oma/) | 43 | 0 |
| [lactobacillales_oma](lactobacillales_oma/) | 48 | 1 |

Paths in `alignments.tsv` start here in `data/`. Each directory retains the original `families.tsv` download manifest, which also lists families and intermediate files outside this collection. The compressed FASTA files retain their original names and sequence identifiers.
