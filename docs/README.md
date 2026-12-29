# Curupixá applications

| Program | Input | Output |
| --- | --- | --- |
| [dna-tree](dna-tree.md) | Aligned DNA | An unrooted tree with distance-based branch lengths |
| [discrete-branches](discrete-branches.md) | Aligned DNA, or unordered characters with a starting tree | An unrooted tree from likelihood search and distances between topologies |
| [vector-align](vector-align.md) | Ordered numerical rows with shared features | Matched row indices, gaps, original cosine similarities and optional comparison to a full search |

## From an alignment to a fitted tree

[Install the programs](https://github.com/leomrtns/curupixa-apps#build-and-run) or build each independently using its guide. Run the commands from the repository root. Use the first 16 genomes in file order to keep this example small. Retain all 9,460 columns, including gaps and constant sites.

```bash
# Extract whole FASTA records, including any wrapped sequence lines.
gzip -cd data/70s-resolution/16S23S5S_consensus.fasta.gz |
  awk '/^>/ {n++} n <= 16' > sample.fa

# Each likelihood search can change both topology and lengths.
# Neighbour joining supplies the initial tree inside the program.
discrete-branches --mode compare --points 8 sample.fa > fitted.nwk
```

Open `fitted.nwk` in a Newick tree viewer. The terminal reports how many rearrangements each search accepted, the distances between trees and which tree was saved. Both programs write a single tree to standard output and diagnostics to standard error. A non-zero exit status signals failure. Use `--help` for command syntax.

## Choose a test input

All alignments are gzip-compressed FASTA files. Paths below start in `data/`.

| Example | Input | Records × columns |
| --- | --- | ---: |
| DNA with ambiguous bases | `70s-resolution/16S23S5S_consensus.fasta.gz` | 691 × 9,460 |
| Multiple operon copies per genome | `70s-resolution/operon.fasta.gz` | 1,198 × 8,329 |
| Compare amino acids and structural states | `oma/lactobacillales/HOG_F1038473_aa.fa.gz` and `HOG_F1038473_3di.fa.gz` | 448 × 693 each |

### Ribosomal DNA

The [70S collection](https://github.com/leomrtns/curupixa-apps/tree/main/data/70s-resolution) includes one consensus per genome with IUPAC ambiguity codes. The concatenation covers 16S (columns 1–2,942), 23S (2,943–8,497) and 5S (8,498–9,460), counting from one.

In `operon.fasta.gz`, remove the final underscore and copy number to group records by genome. The 198 genomes have two to eight records each. Keep the full labels for tree tips, including copies with identical sequences. Only 30 genome numbers occur in both files.

### OMA gene families

The [catalogue](https://github.com/leomrtns/curupixa-apps/blob/main/data/oma/alignments.tsv) lists 92 alignments by collection and root hierarchical orthologous group (HOG). Paths start in `data/oma/`. The 91 pairs of files share identifiers, row order and gap positions. `HOG:F1038459` has only a 3Di file. Interpret 3Di letters as unordered structural states.

In the catalogue, `components` counts ancestral groups merged into a root family. `multicopy_genomes` counts genomes with at least two proteins in that family.

Use `distinct_aa` and `distinct_3di` to count distinct aligned strings containing at least one observed state. `unknown_3di` counts rows containing only `X` and gaps. `gap_percent` gives the percentage of alignment cells containing a dash. The example above has 335 distinct strings in each alphabet and no wholly unknown rows.

```bash
# Map each protein to the five-character prefix in the genome table.
gzip -cd data/oma/lactobacillales/HOG_F1038473_aa.fa.gz |
  awk '/^>/ {print substr($1, 2) "\t" substr($1, 2, 5)}'
```

For example, `STRE400379` maps to `STRE4`. Join on `genome_code` in the [genome table](https://github.com/leomrtns/curupixa-apps/blob/main/data/oma/genomes.tsv). Archive and UniProt taxonomy identifiers differ for ten codes.

## Sources and terms

- [70S-resolution](https://github.com/quadram-institute-bioscience/70S-resolution/tree/eea65e285b42f0505a80900c2604e3cb05d135b6/026_results) supplies the unmodified consensus alignment under the [upstream GPLv3 licence](https://github.com/leomrtns/curupixa-apps/blob/main/data/70s-resolution/LICENSE). The study author supplied the separate operon alignment.
- [OMA](https://doi.org/10.1093/nar/gkaa1007) families were grouped and aligned with FoldMason using [genefam-dist](https://github.com/leomrtns/genefam-dist/tree/cad0932921bf55d241d4c3d9eb5301c39dd059e9/scripts). [OMA terms](https://omabrowser.org/oma/terms_of_use/) specify CC BY 4.0 with possible third-party exceptions.
- Names come from the [UniProt Consortium species list 2025_03](https://github.com/NVIDIA/digital-biology-examples/blob/c9c815320d25671a4dccb7da315907b0eba822df/examples/nims/boltz-2/boltz2_client/data/speclist.txt) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the [OMA archive](https://github.com/DessimozLab/omamo/blob/4cbb069314e85afda1a24bc96a94309fa5cd2e7c/data/oma-species.txt) for four missing codes. Fourteen renamed codes matched the archive by unique taxonomy identifier.
