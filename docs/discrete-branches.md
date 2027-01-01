# discrete-branches

Search for an unrooted tree by maximum likelihood. Start from a DNA alignment or supply your own starting tree. To find out whether restricting branch lengths changes the inferred relationships, compare the resulting splits and quartets.

[Search options](#search-options) · [Tree distances](#read-the-distances) · [Models](#models-and-inputs) · [Experiment](#does-discretisation-save-time) · [Build](#build-independently)

## Search a DNA alignment

Use the `sample.fa` alignment from the [16-genome example](README.md#from-an-alignment-to-a-fitted-tree). Each command builds a neighbour-joining (NJ) starting tree from Jukes–Cantor distances. The search can change the topology and branch lengths throughout.

```bash
# Keep both final trees. Use the continuous result as a comparison,
# without giving it to the discrete search as a starting tree.
discrete-branches sample.fa > continuous.nwk
discrete-branches --mode grid --points 4 --reference continuous.nwk \
  sample.fa > four.nwk

# Run two independent searches and save the higher-scoring tree.
discrete-branches --mode compare --points 8 sample.fa > best.nwk
```

Standard output contains one Newick tree. Standard error reports the starting method, allowed lengths, accepted swaps, stopping condition and distances. The field `logL` gives the sum of the natural log likelihoods of all columns. The search is deterministic and runs in one process.

## Read the distances

In the 16-genome comparison the output includes these lines.

```text
distance=start_grid rf=6 quartet_disagreements=110 quartets=1820
distance=start_full rf=6 quartet_disagreements=110 quartets=1820
distance=grid_full rf=0 quartet_disagreements=0 quartets=1820
```

Each search changed three of the starting tree’s 13 internal splits. The third line establishes that they ended on the same topology. Two trees can have identical distances from NJ while disagreeing with each other.

- `rf` is the unrooted Robinson–Foulds distance. It counts non-trivial splits present in only one tree. Replacing one split in a binary tree contributes two. With n tips, divide by 2(n − 3) for the fraction of internal splits that differ between two binary trees.
- `quartet_disagreements` counts four-tip subsets with different induced topologies. Divide by `quartets` for the fraction affected. A disagreement includes a resolved quartet compared with an unresolved one. Above 200 tips, the program reports RF alone because exhaustive quartet enumeration grows as the fourth power of the tip count.
- `reference_start` and `reference_grid` or `reference_full` compare each tree with `--reference`. The program matches tips by name and uses the reference only after the searches. These distances ignore all lengths and rooting declarations.

## Search options

| `--mode` | What the program does |
| --- | --- |
| `full` (default) | Search topologies with continuously variable branch lengths. |
| `grid` | Restrict every real edge to one of `--points` allowed lengths. Choose 2 to 8, with 8 as the default. |
| `compare` | Run both searches from the original topology, independently. Print their distances and save the tree with the higher log likelihood. Ties favour `full`. |
| `refine` | Start a continuous topology search from the final grid tree. The second phase can make further swaps. Save the continuous result. |

Each round considers both nearest-neighbour interchanges (NNIs) around every internal edge. For a split `AB|CD` the alternatives are `AC|BD` and `AD|BC`, where each letter represents a whole subtree. The search refits the central length for all three arrangements while holding the surrounding lengths fixed. A swap must improve on the refitted original arrangement by more than 10⁻⁷ log units. The search accepts the largest qualifying improvement over the current tree, then updates lengths across the tree. Trying exchanges before the first length sweep helps when long terminal branches would otherwise mask a poor initial split.

`stop=stable` means that `--patience` consecutive scans found no improving exchange (minimum and default 2). `stop=tolerance` means a scan found no exchange and its length sweep gained less than 10⁻⁶ log units. `stop=limit` means the search reached `--rounds` (default 100 per phase). Increase either limit to check sensitivity. These are local searches. The final tree may depend on the starting tree and need not be the global optimum.

`--min` and `--max` bound lengths in expected changes per character. The automatic bounds use the starting lengths and model saturation, as described below. Each edge uses one length across all sites. A binary unrooted tree has 2n − 3 edges, so 16 tips give 29 lengths, including 13 internal lengths. The grid reserves its smallest value for nearly zero edges. The remaining values adapt once to the starting tree. The terminal lists the actual values as `grid_lengths`.

### Automatic length bounds

By default the positive lower optimisation bound is one floating-point spacing at the smaller of the shortest positive starting edge and one observed change per alignment column. The upper bound is the larger of that starting scale and the duration at which the model’s slowest exponential contrast falls below machine precision. These values use the equal-rates or Kimura model selected by this application. `--min` and `--max` override them independently. A single very long edge therefore cannot raise the lower bound above ordinary short estimates. The diagnostic records both effective bounds and the starting minimum and maximum. The original distance estimates, including exact zeros, remain available from `dna-tree`.


## Models and inputs

Supply aligned DNA in FASTA or a NEXUS nucleotide matrix. For NJ, each pair contributes positions where both bases are known. If corrected distances saturate or pairs have no overlap, supply an initial tree as the second filename. Give every row a unique label matching its tip exactly, including the full FASTA description after `>`.

The default Jukes–Cantor model (JC69) gives equal frequencies and equal rates of change to the four bases. Use `--kappa 2` for the Kimura two-parameter model (K80) with double the rate for a transition (A ↔ G or C ↔ T) relative to each transversion. The likelihood sums over compatible states for DNA ambiguities. R allows A or G. N, X, `?` and gaps allow any base.

For unordered characters use `--states` and supply a tree. The Mk model gives equal rates to every change between distinct states. List the full alphabet using unique uppercase letters or digits. X, `?` and gaps mean missing. For example, `--states ACDEFGHIKLMNPQRSTVWY` treats 3Di structural symbols as 20 unordered states.

```bash
# The columns represent five binary traits. Let the search rearrange
# the initial tree and estimate lengths for the resulting branches.
printf '>A\n00001\n>B\n00011\n>C\n10?11\n>D\n10-11\n' > traits.fa
printf '[&U] ((A,C),(B,D));\n' > traits-start.nwk
discrete-branches --states 01 traits.fa traits-start.nwk > traits.nwk
```

Keep constant columns. The models assume independently sampled characters, including those without variation. At least one column must have observations in two or more taxa. For a tip without shared observations its length is unconstrained.

### Starting trees

Topology search requires at least four tips and a binary unrooted topology. Supply one Newick or NEXUS tree. A top node with two or three children can represent a binary unrooted tree. An unmarked Newick tree defaults to rooted in Curupixá. The search warns when discarding a biological root or internal labels such as support values. Missing lengths start at 0.1 and negative lengths become zero before bounding.

The returned `[&U]` tree places the storage root halfway along the edge to the alphabetically first tip. Both halves together give one fitted length, so either half can be below `--min`. The stem above the root contributes nothing to the likelihood.

### Retaining a supplied topology

`--fixed` retains the earlier `fit-branches` behaviour for a supplied tree. It preserves the rooting declaration and multifurcations. Use `--fixed --rounds 0` to rescore a saved tree with the same model and bounds. For instance, a two-tip alignment differing at one of four sites gives the JC69 estimate −¾ ln(⅔) ≈ 0.304099 substitutions per site along the path.

```bash
# Under these reversible models only the total length is identifiable.
# Preserve the starting ratio of 2 to 3 when dividing the fitted path.
printf '>A\nAAAA\n>B\nAAAT\n' > pair.fa
printf '[&U] (A:0.04,B:0.06);\n' > pair.nwk
discrete-branches --fixed pair.fa pair.nwk > pair-fitted.nwk
discrete-branches --fixed --rounds 0 pair.fa pair-fitted.nwk > checked.nwk
```

The default fixed fit takes at most 20 rounds. Each round tests joint updates, shorter continuous steps and a single-edge fallback. Two successive continuous updates can also give a direction for a longer step. The continuous search uses bounded Newton steps with bisection. The fixed grid uses logarithmic spacing including both bounds, with 8 points by default. To reproduce the former default grid size set `--points 32` with `--fixed --mode grid`. In fixed refinement the better of the original bounded lengths and grid fit supplies the continuous starting lengths. The initial adjustments still apply with zero rounds.

## Does discretisation save time?

For these alignments, use continuous search as the default. Eight allowed lengths sometimes saved time by reaching a different stopping point. A second, continuous search from a discrete tree took longer than continuous search from NJ.

### 70S alignments

Each search started from ordinary NJ using the first n records in file order and all 9,460 columns. These are nested subsets of one alignment. Times are medians of five runs in seconds. Split and quartet counts compare each discrete result with the continuous result, which serves as a reference. The true tree is unknown.

| Tips | Continuous | 4 lengths | 8 lengths | Internal splits replaced, 4 / 8 | Disagreeing quartets, 4 / 8 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.038 | 0.037 | 0.043 | 0 / 0 | 0 / 0 |
| 32 | 0.136 | 0.131 | 0.145 | 0 / 0 | 0 / 0 |
| 64 | 0.598 | 0.567 | 0.545 | 3 / 2 | 183 / 957 |
| 128 | 2.091 | 2.055 | 1.782 | 25 / 16 | 133,801 / 32,492 |

On 128 tips, continuous search accepted 34 swaps and replaced 31 of the initial 125 splits. The eight-length search accepted 24 swaps. The two results disagreed on 12.8% of internal splits and 0.305% of the 10,668,000 quartets. Ten of the 16 disputed continuous branches had lengths below 1/9,460. This threshold describes length only. It gives no measure of statistical support.

Starting continuous search from the eight-length tree took another seven swaps. Overall time rose to 2.622 seconds and nine splits still differed from the direct continuous result. Increasing `--patience` from 2 to 12 left the final topologies unchanged across all four sample sizes and five searches.

For an equal number of accepted swaps, repeat each direct search five times at 128 tips with `--rounds 12`. Each accepted 12 swaps in 12 rounds. Median elapsed time was 0.954 seconds for continuous lengths, 1.006 for four lengths and 1.084 for eight. The shorter eight-length run above completed fewer rounds. Precomputing transitions alone did not give a speed advantage per round.

### Known trees

To measure recovery, we simulated 30 independent 32-tip trees and 600 DNA sites per tree under JC69. At each step a uniformly selected pair of groups merged until three met at the top vertex. Each edge had an independent length uniform on the log scale between 0.002 and 0.08. The experiment used seeds 2000–2029, separate from the exploratory runs used to choose search order and grid spacing.

| Search | Mean missed splits out of 29 | Mean quartet disagreement | Median milliseconds |
| --- | ---: | ---: | ---: |
| Starting NJ tree | 2.60 | 3.854% | Included below |
| Continuous | 2.10 | 3.234% | 27.7 |
| 4 lengths | 2.10 | 3.073% | 26.8 |
| 8 lengths | 2.17 | 3.292% | 27.3 |
| 4 then continuous | 2.07 | 3.141% | 40.1 |
| 8 then continuous | 2.13 | 3.244% | 43.5 |

Each tree contributes 35,960 quartets. The four-length search missed fewer splits than continuous search on two alignments, more on two and the same number on 26. Each of the three direct likelihood searches recovered the exact generating topology twice out of 30 trials. The small differences in these averages do not establish a general advantage.

A second set used 10 independent 128-tip trees with the same simulation procedure and 600 sites per tree (seeds 3000–3009). Only the three direct searches were timed.

| Search | Mean missed splits out of 125 | Mean quartet disagreement | Median milliseconds |
| --- | ---: | ---: | ---: |
| Starting NJ tree | 10.3 | 3.661% | Included below |
| Continuous | 6.8 | 1.455% | 388 |
| 4 lengths | 6.7 | 1.237% | 372 |
| 8 lengths | 6.8 | 1.454% | 384 |

Four lengths recovered more splits than continuous search in four cases, the same number in four and fewer in two. Each grid was faster than continuous search on five of the ten alignments. A difference between the inferred trees alone cannot establish which search recovered more of the true topology.

### Reproduce the comparison

The [experiment script](https://github.com/leomrtns/curupixa-apps/blob/main/apps/discrete-branches/experiment.py) uses Python 3 and the installed program. Run `python3 apps/discrete-branches/experiment.py run-results` from the repository root. It creates a new directory with alignments, trees, logs and a table. In the [saved measurements](https://github.com/leomrtns/curupixa-apps/blob/main/apps/discrete-branches/results.tsv), `rf` counts splits and `qd` counts quartet disagreements. In two-phase runs `+` separates the grid and continuous counts.

Five timed runs per case rotated the method order. Times include reading the alignment, NJ, topology search and the default distance reports. Separate runs compared the saved trees with the reference and checked that specifying it left the output unchanged. The simulation tables report the median of the per-alignment medians. Timings varied across runs on this shared Linux machine (AMD EPYC 9V74, GCC 14.2, Release builds and [Curupixá c7dbc92](https://github.com/leomrtns/curupixa/tree/c7dbc92)).

## Build independently

Install [Curupixá](https://leomrtns.github.io/curupixa/#/build-systems) with General phylogenetics enabled. Set `prefix` to its installation directory.

```bash
# Use -S . instead when building from a copy of apps/discrete-branches.
cmake -S apps/discrete-branches -B build-discrete -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build build-discrete
(cd build-discrete && ctest --output-on-failure)
export PATH="$PWD/build-discrete:$PATH"
```

[main.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/discrete-branches/main.c) uses `crpx_tree_neighbour_joining()`, `crpx_tree_rf_distance()` and `crpx_tree_quartet_distance()`. [search.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/discrete-branches/search.c) uses `crpx_tree_swap_subtrees()` for accepted moves and `crpx_likelihood_evaluate()` to check the sum of local gains against full pruning. [fit.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/discrete-branches/fit.c) uses Curupixá’s directional likelihoods for `--fixed`.

For p distinct site patterns, k states and n tips, storing conditional likelihoods on both sides of the edges takes order n × p × k memory. A scan checks two alternatives for each of the n − 3 internal edges. With fixed limits on the number of length trials, each scan also takes order n × p × k time. Both searches reuse the same four surrounding subtree calculations for the three possible arrangements.

The grid reserves one point for the lower bound. With three or more points, the remaining initial values follow logarithmic spacing from the shortest starting edge representing at least half an expected change across the alignment to the longest edge. If that interval is empty, the program uses the supplied bounds and alignment width. It groups square roots of the starting lengths around their nearest centres for 16 iterations. Squaring the resulting centres gives lengths in the original units. The lower bound stays fixed. Empty groups keep their previous centres. For JC69 and Mk with k states, each pattern likelihood is linear in `1 − exp(−kt/(k−1))` for an edge of length t with the other lengths fixed. The sum of log likelihoods is concave in that variable. The continuous search uses safeguarded Newton steps. The grid search uses the derivative to narrow the choice to two neighbours, including an endpoint when the derivative has a constant sign. K80 uses a golden-section search or checks every grid length.

## References

- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359) derives pruning and the effect of root placement on sequence likelihood.
- [Lewis (2001)](https://doi.org/10.1080/106351501753462876) describes Mk and the effect of retaining only variable characters.
- [Robinson and Foulds (1981)](https://doi.org/10.1016/0025-5564(81)90043-2) define the split distance.
- Curupixá documents the [likelihood](https://leomrtns.github.io/curupixa/#/characters) and [tree distance](https://leomrtns.github.io/curupixa/#/distances) APIs.
