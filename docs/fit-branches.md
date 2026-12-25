# fit-branches

Estimate branch lengths by maximum likelihood on a supplied topology. The output is a Newick tree with the fitted lengths. You can also score existing lengths or measure how much the fit changes when each length must come from a short list.

## Fit a tree

Supply one tree in Newick or NEXUS and an alignment with one row per tip. Names must match exactly, in any order. For FASTA, the name includes the full header after `>`. A tree from any program will work if its labels match.

```bash
# This alignment differs at one of four sites. The initial path has length 0.1.
printf '>A\nAAAA\n>B\nAAAT\n' > pair.fa
printf '[&U] (A:0.04,B:0.06);\n' > pair.nwk

# Compare continuous lengths with five allowed values between 0.01 and 1.
fit-branches --mode compare --points 5 --min 0.01 --max 1 \
  pair.fa pair.nwk > pair-fitted.nwk 2> fit.log
cat fit.log
```

The Jukes–Cantor estimate for a difference proportion of ¼ is −¾ ln(⅔), or 0.304099 substitutions per site along the path. The best allowed path on this grid is 0.316228. The final lines of `fit.log` report `full_minus_grid=0.000676725280` and `selected=full logL=-8.893130311623`. The output divides the fitted path in the starting ratio of 2 to 3.

## Choose the search

`logL` is the sum, over all columns, of the natural logarithm of the probability of each observed column. Higher values indicate a better fit for the same data and model. Both searches use the full alignment likelihood. The grid restricts the candidate lengths.

| `--mode` | Search and returned tree |
| --- | --- |
| `full` (default) | Vary lengths continuously within the bounds. |
| `grid` | Round each initial length to the nearest allowed value in absolute distance. Search only the allowed lengths. |
| `compare` | Fit both ways from the same initial lengths, rounding only for the grid. Return the higher-scoring fit, preferring continuous lengths on a tie. |
| `refine` | Fit the grid first. Start a continuous search from whichever scores higher, the grid result or the original bounded lengths. |

`--min` and `--max` set positive bounds, by default 10⁻⁸ and 3. The `--points` values (default 32, minimum 2) are equally spaced on a logarithmic scale and include both endpoints. A single length applies to every column on a branch. Each accepted update improves the likelihood of the whole tree under the original model.

`--rounds` limits each search separately to 20 rounds by default. A round proposes lengths for all branches. `stop=tolerance` means that the last round improved the score by at most 10⁻⁷ log units or a larger allowance for floating-point rounding. For `stop=limit`, try more rounds. Both searches can reach local optima. A negative `full_minus_grid` means the continuous search found a worse solution. Try `refine` in that case.

```bash
# Recalculate the likelihood of a saved tree without updating the lengths.
# Use the same model and bounds as before. Initial length adjustments still apply.
fit-branches --rounds 0 --min 0.01 --max 1 pair.fa pair-fitted.nwk > checked.nwk
```

## Observations and tree interpretation

For aligned DNA in FASTA or NEXUS, the default Jukes–Cantor model (JC69) assumes equal base frequencies and equal substitution rates. Set `--kappa 2` for the Kimura two-parameter model (K80) with twice the rate for a transition (A ↔ G or C ↔ T) as for each transversion. The ratio stays fixed. DNA ambiguity codes allow all compatible bases. For example, R allows A or G. N, X, `?` and gaps allow any base.

For unordered characters, list the complete alphabet with `--states`. The Mk model gives the same rate to every change between distinct states. Use unique digits or uppercase letters except X. X, `?` and gaps mean missing. For example, `--states ACDEFGHIKLMNPQRSTVWY` treats 3Di structural symbols as 20 unordered states. The FASTA rows may also represent discrete traits.

```bash
# Five binary traits, including constant columns. Keep the four-way split.
printf '>A\n00001\n>B\n00011\n>C\n10?11\n>D\n10-11\n' > traits.fa
printf '[&R] (A,B,C,D);\n' > star.nwk
fit-branches --states 01 traits.fa star.nwk > traits.nwk
```

Include constant columns. These models assume independently sampled columns, including those without variation. Branch lengths are expected changes per character. The program warns about tips with no observations shared with another tip. Their lengths carry no evidence about divergence. At least one column must have observations for two or more taxa.

The fit preserves multifurcations and the rooting declaration. Use `[&U]` for unrooted or `[&R]` for rooted trees. Curupixá treats an unmarked Newick tree as rooted. All three models are stationary and reversible, so moving the root along an edge leaves the likelihood unchanged.

Missing lengths start at 0.1. Negative inputs become zero before the bounds apply. For a root with two children, the likelihood identifies only the sum of the two lengths. The bounds and grid apply to this sum. The output preserves the initial proportions, using equal halves if both lengths start at zero. A stem above the root retains its input value and contributes nothing to the score.

## Effect of discretisation on the 70S example

The [16-genome example](README.md#from-an-alignment-to-a-fitted-tree) uses all 9,460 columns, comprising 974 distinct patterns. To reproduce individual fits, keep the same BioNJ starting tree and JC69 model.

```bash
# Run each fit separately so the cost of one search excludes the other.
fit-branches sample.fa start.nwk > continuous.nwk
for n in 16 32 64; do
  fit-branches --mode grid --points "$n" sample.fa start.nwk > "grid-$n.nwk"
done
fit-branches --mode refine --points 32 sample.fa start.nwk > refined.nwk
```

| Search | Final log likelihood | Rounds | Elapsed seconds |
| --- | ---: | ---: | ---: |
| Continuous | −21,951.611 | 12 | 0.68 |
| 16 lengths | −22,055.995 | 3 | 0.25 |
| 32 lengths | −22,009.886 | 7 | 0.92 |
| 64 lengths | −21,962.034 | 5 | 1.14 |
| 32 lengths then continuous | −21,951.611 | 7 + 11 | 1.47 |

The 16-point search finished fastest and lost 104.38 log units relative to the continuous fit. The finer grids recovered more of the score but took longer. On this alignment the continuous search alone gave the best balance. The cost depends on the number of patterns, grid points and rounds.

Times are medians of five single-process runs per row, including file input and output, on Linux with an AMD EPYC 9V74, GCC 14.2, Release builds and [Curupixá c7dbc92](https://github.com/leomrtns/curupixa/tree/c7dbc92). Median peak resident memory was approximately 5.5 MiB in each case. All searches reached the stopping tolerance.

## Build independently

Install [Curupixá](https://leomrtns.github.io/curupixa/#/build-systems) with General phylogenetics enabled. Set `prefix` to its installation directory.

```bash
# Use -S . instead when building from a copy of apps/fit-branches.
cmake -S apps/fit-branches -B build-fit -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build build-fit
(cd build-fit && ctest --output-on-failure)
export PATH="$PWD/build-fit:$PATH"
```

[main.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/fit-branches/main.c) converts observations to weighted patterns. [fit.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/fit-branches/fit.c) matches labels once with `crpx_likelihood_binding_new()`. Each round uses `crpx_likelihood_directions_new()` to compute conditional likelihoods on both sides of every edge. This lets the search vary one length while holding the others fixed.

`crpx_likelihood_evaluate_branch_length()` supplies derivatives for bounded Newton steps with bisection. `crpx_likelihood_evaluate_branch_grid()` checks every allowed length using precomputed transition matrices. When simultaneous changes fail to improve the whole tree, the continuous search tries smaller steps. Both searches can fall back to changing just the most promising branch. The continuous search also tests longer steps along the direction of two successive updates.

## References

- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359) derives the likelihood calculation for sequence data.
- [Lewis (2001)](https://doi.org/10.1080/106351501753462876) describes Mk and the effect of retaining only variable characters.
- The [Curupixá likelihood API](https://leomrtns.github.io/curupixa/#/characters) explains site patterns, transition tables and branch scores.
