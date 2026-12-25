# OMA gene family alignments

Use the [alignment catalogue](https://github.com/leomrtns/curupixa-apps/blob/main/data/alignments.tsv) to choose a gene family by name, size or identifier. Use the [genome table](https://github.com/leomrtns/curupixa-apps/blob/main/data/genomes.tsv) to match each sequence to its source organism. Both tables are tab-separated text files.

| Collection | Root families | Genome codes | Protein records | Amino-acid files | 3Di files |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Enterobacterales](https://github.com/leomrtns/curupixa-apps/tree/main/data/enterobacterales_oma) | 43 | 224 | 71,329 | 43 | 43 |
| [Lactobacillales](https://github.com/leomrtns/curupixa-apps/tree/main/data/lactobacillales_oma) | 49 | 144 | 31,775 | 48 | 49 |

The collection names identify the groups used for the OMA downloads. Taxonomic classifications can differ between releases. Each protein counts once, even when represented in two alphabets. Twenty root families occur in both collections, giving 72 distinct root family identifiers across 92 alignments.

## Read one family

Start with the smaller of the two alignments for `HOG:F1038376`, a family annotated as class I SAM-dependent methyltransferase. In the filenames an underscore replaces the colon. Run these commands from the repository root.

```bash
# Count protein records in the Lactobacillales alignment.
family=data/lactobacillales_oma/HOG_F1038376
gzip -cd "${family}_aa.fa.gz" | grep -c '^>'

# Find every protein from genome STRE4 in that alignment.
gzip -cd "${family}_aa.fa.gz" | grep '^>STRE4'

# Look up the genome name in the tab-separated table.
awk -F '\t' '$1 == "STRE4" {print $2}' data/genomes.tsv
```

The alignment has 443 proteins from 143 genomes and 626 columns. Two headers, `>STRE400988` and `>STRE401734`, share the five-character code `STRE4`. Both proteins come from *Streptococcus equi* subsp. *equi* strain 4047. Keep the full identifiers as gene tree tip labels. Use their prefixes to map those tips to the same genome.

The Enterobacterales alignment of this family has 1,521 proteins and 1,386 columns. FoldMason aligned each collection separately, so the same column number in the two files can refer to different positions.

## Choose an alphabet

Each compressed FASTA file contains one aligned sequence per protein. The suffix identifies the observations at each position.

| Suffix | Meaning | How to interpret a column |
| --- | --- | --- |
| `_aa.fa.gz` | Amino acids | Letters represent residues. |
| `_3di.fa.gz` | 3Di structural alphabet | Letters encode the spatial relationship of a residue to a neighbour in three dimensions. Treat the states as unordered categories. |

Within each of the 91 pairs, the identifiers, row order, alignment width and gap positions agree. A dash indicates a gap in either file. Although the alphabets share letters, applying an amino-acid substitution matrix to 3Di characters would give those letters the wrong meaning.

The Lactobacillales family `HOG:F1038459`, annotated as DNA gyrase subunit A, has a [3Di alignment](https://github.com/leomrtns/curupixa-apps/blob/main/data/lactobacillales_oma/HOG_F1038459_3di.fa.gz) with 288 records and 966 columns. Its amino-acid file is absent. Select rows with a non-empty `aa_file` when both alphabets are required.

## Find families in the catalogue

OMA groups proteins descended from one gene at a specified ancestral level into a hierarchical orthologous group (HOG). A duplication before that level can give rise to several HOGs within one older family. The download grouped them by their shared root HOG. Several proteins from the same genome can therefore occur in one alignment.

In [alignments.tsv](https://github.com/leomrtns/curupixa-apps/blob/main/data/alignments.tsv), use `dataset` and `root_hog_id` together to identify one row.

| Columns | Meaning |
| --- | --- |
| `description` | Annotation recorded by the downloader from the first component HOG. Individual proteins may have different functions. Six rows lack a description in the original manifest. |
| `records`, `columns` | Number of FASTA identifiers and aligned positions, including gap positions in the width. |
| `genomes`, `multicopy_genomes` | Number of distinct five-character prefixes and the number represented by at least two proteins. Every alignment has some repeated prefixes. |
| `components` | Number of level-specific HOGs listed in `component_hogs` in the original manifest. |
| `aa_file`, `three_di_file` | Paths relative to `data/`. An empty cell indicates a missing file. |

For example, to find small paired datasets, sort the amino-acid files by the number of cells in the alignment.

```bash
# Print the cell count and the file path for the three smallest pairs.
awk -F '\t' 'NR > 1 && $9 != "" {print $4 * $5, "data/" $9}' data/alignments.tsv |
  sort -n | head -3
```

The first result has 277,318 cells (443 × 626). The two original `families.tsv` manifests contain 2,570 and 1,305 download entries respectively. Their paths refer to intermediate files from the larger downloads. The counts in the catalogue come from the compressed alignments in this repository.

## Translate genome codes

Read the first five characters after `>`, including any digits. For instance, the genome in `STRE400988` is `STRE4` and the protein number is `00988`. Preserve leading zeroes. Distinct codes can identify strains of the same species, so counting codes gives a genome count.

The [genome table](https://github.com/leomrtns/curupixa-apps/blob/main/data/genomes.tsv) contains one row per observed `genome_code`. Within the named `dataset`, `alignments` counts families containing that genome and `records` counts its proteins across those families. For example, `STRE4` occurs in 49 alignments with 182 proteins in total.

To create a two-column mapping for a gene tree, extract the full protein identifier and genome prefix from each FASTA header. The command below writes 443 tab-separated rows in alignment order. The first row associates protein `STRES01897` with genome `STRES`.

```bash
# Use either alphabet once for a paired alignment.
gzip -cd data/lactobacillales_oma/HOG_F1038376_aa.fa.gz |
  awk '/^>/ {print substr($1, 2) "\t" substr($1, 2, 5)}' > protein-to-genome.tsv
```

The table records two historical sources for the names and National Center for Biotechnology Information (NCBI) taxonomy identifiers.

- `scientific_name` uses the UniProt 2025_03 name for an exact code match. For `EDWTE`, `HAES1`, `KLEOK` and `LACKZ` it uses the archived OMA name. Their `uniprot_taxid` cells are empty.
- `oma_archive_code` and `oma_archive_taxid` record the archived OMA entry. Of the 368 observed codes, 354 matched directly. The other 14 had a unique match by UniProt taxonomy identifier in the archive. For example, `FRUST` corresponds to the earlier code `LACSM` for taxon 714313.
- Ten codes appear in both sources with different taxonomy identifiers. For example, the OMA archive gives 511145 for `ECOLI` and UniProt gives 83333. Use `genome_code` to join these tables to the alignments. For work that depends on taxonomic rank or a particular database release, check the corresponding source record.

## Sources and attribution

- [OMA database](https://omabrowser.org/) and [OMA API](https://omabrowser.org/api/docs). The family manifests, protein identifiers, sequences and 3Di strings came from OMA. The original release number and run settings are unavailable in this checkout. The [OMA terms of use](https://omabrowser.org/oma/terms_of_use/) specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) unless otherwise stated. Individual sequences and annotations may carry third-party rights. Cite the [OMA database](https://doi.org/10.1093/nar/gkaa1007) when using these data.
- [genefam-dist downloader](https://github.com/leomrtns/genefam-dist/blob/cad0932921bf55d241d4c3d9eb5301c39dd059e9/scripts/download_oma_hogs.py) and [alignment script](https://github.com/leomrtns/genefam-dist/blob/cad0932921bf55d241d4c3d9eb5301c39dd059e9/scripts/align_oma_hogs.py). These describe the root-HOG grouping and the preparation of paired inputs for [FoldMason](https://github.com/steineggerlab/foldmason). The links identify the version consulted for this guide.
- [OMA species list archived by the Dessimoz Lab](https://github.com/DessimozLab/omamo/blob/4cbb069314e85afda1a24bc96a94309fa5cd2e7c/data/oma-species.txt). Source of the archive codes, taxonomy identifiers and four names.
- [UniProt Consortium, controlled vocabulary of species](https://github.com/NVIDIA/digital-biology-examples/blob/c9c815320d25671a4dccb7da315907b0eba822df/examples/nims/boltz-2/boltz2_client/data/speclist.txt), release 2025_03, 18 June 2025. Names and taxonomy identifiers were selected for the observed genome codes and combined with OMA records. UniProt distributes this vocabulary under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
