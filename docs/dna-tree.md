# dna-tree

Infer an unrooted tree from aligned DNA. Use the Newick file to inspect relationships or as the starting topology for a likelihood analysis. The defaults are BioNJ and Jukes–Cantor distances.

## First tree

Supply at least three aligned sequences in FASTA or a NEXUS nucleotide matrix. Give each row a unique name. Curupixá uses the whole FASTA header after `>`, including any description.

```bash
# Four aligned sequences. R means A or G, N and ? are unknown.
printf '>A\nAAAAA?TA\n>B\nAAAAANTG\n>C\nGAAARTTA\n>D\nGAAATTTA\n' > dna.fa

# Require at least six unambiguous positions in every pair.
dna-tree --min-sites 6 dna.fa > dna.nwk
```

The output starts with `[&U]` and groups A and B on one side of an internal branch, C and D on the other. The terminal reports `minimum_pair_overlap=6`. This counts the usable columns for the pair with the fewest observations. It counts repeated columns each time they occur.

## Choose the distances and method

For each pair, a column contributes if both rows have a single known base. U counts as T. This excludes gaps and ambiguous bases separately for each pair. Use `--min-sites N` to reject poorly covered pairs. The default is one.

| `--distance` | Quantity used for the tree |
| --- | --- |
| `jc69` | Expected substitutions per site under the Jukes–Cantor model, with equal base frequencies and equal rates of change |
| `k2p` | Expected substitutions per site under Kimura's two-parameter model, which distinguishes transitions (A ↔ G or C ↔ T) from other changes |
| `p` | Proportion of usable columns in which the bases differ |

A correction can become infinite. For example, Jukes–Cantor reaches this limit at 75% differences. Check the pair named in the diagnostic. To work with observed differences, rerun with `--distance p`.

```bash
# Use classical neighbour joining and the observed fraction of differences.
dna-tree --method nj --distance p dna.fa > observed.nwk
```

Neighbour joining (`nj`) repeatedly joins pairs and estimates their distances to the remaining groups. BioNJ (`bionj`) uses estimates of distance variance when updating those distances. Both methods constrain negative estimates to zero. On export, `dna-tree` gives each inferred edge shorter than `--min-length` that minimum length (default $10^{-12}$ in the units of the selected distance). This includes terminal edges between identical sequences and each stored half of an edge divided by the root. The warning gives the number of adjusted edges. Use `--min-length 0` to reproduce the original nonnegative BioNJ or NJ estimates. The output records an unrooted tree even when the outer parentheses have two children.

## Build independently

Install [Curupixá](https://leomrtns.github.io/curupixa/#/build-systems) with General phylogenetics enabled. Set `prefix` to its installation directory. To read `.gz` files directly, enable `CURUPIXA_ENABLE_ZLIB` when building the library.

```bash
# Use -S . instead when building from a copy of apps/dna-tree.
cmake -S apps/dna-tree -B build-dna -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build build-dna
(cd build-dna && ctest --output-on-failure)
export PATH="$PWD/build-dna:$PATH"
```

In [main.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/dna-tree/main.c), `crpx_alignment_read()` groups repeated columns. `crpx_alignment_pairwise_distance()` supplies the distances and site counts. `crpx_tree_bionj()` and `crpx_tree_neighbour_joining()` use a symmetric distance matrix. For n sequences the joining step takes order n³ time and n² memory. See the [alignment](https://leomrtns.github.io/curupixa/#/sequences) and [distance](https://leomrtns.github.io/curupixa/#/distances) APIs.

## References

- [Saitou and Nei (1987)](https://doi.org/10.1093/oxfordjournals.molbev.a040454) describe neighbour joining.
- [Gascuel (1997)](https://doi.org/10.1093/oxfordjournals.molbev.a025808) derives BioNJ from a model of distance variance.
