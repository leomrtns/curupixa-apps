# vector-align

Find matching positions in two ordered series of numerical vectors. For example, a row can describe a time window from several sensors or the coordinates of one residue in a precomputed protein representation. Both series must use the same features in the same order. The program reads numerical rows directly and fits any requested alphabet in memory for this pair of inputs.

[Build and run](#build-and-run) · [Choosing a search](#choosing-a-search) · [Checking recovered positions](#checking-recovered-positions) · [Implementation](#implementation)

## Build and run

The independent [source directory](https://github.com/leomrtns/curupixa-apps/tree/main/apps/vector-align) needs C17, CMake 3.16 or later and an installed [Curupixá Core](https://leomrtns.github.io/curupixa/#/core) with `affine.h`, `centroids.h`, `reduction.h` and `transforms.h`. A Core-only installation is sufficient. From the repository root run the following commands, setting `prefix` to the installation directory.

```bash
prefix="$HOME/.local"
cmake -S apps/vector-align -B build/vector-align -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$prefix"
cmake --build build/vector-align
(cd build/vector-align && ctest --output-on-failure)

# Three directions in a query and five observations in the target.
printf '1 0 0\n0 1 0\n0 0 1\n' > query.tsv
printf '%s\n' '-1 0 0' '2 0 0' '0 1 0' '0 0 1' '0 0 -1' > target.tsv
build/vector-align/vector-align --band 0 --check query.tsv target.tsv
```

Supply one finite non-zero vector per row. Use spaces or tabs between values. Blank lines and comments starting with `#` after whitespace or at the beginning of a line are ignored. Compressed inputs require the corresponding codec in Core. In this example the target contains the query starting one observation later. Standard output gives tab-separated row numbers starting at one.

```text
query   target  cosine
1       2       1
2       3       1
3       4       1
```

A dash marks a gap or an unavailable cosine. Skipped ends are omitted. The reported cosine always uses the original columns. A non-zero exit status indicates failure. Scores, search parameters and diagnostics go to standard error, so redirecting standard output gives a clean table.

## Choosing a search

With no options the program fits the full query into the target, allowing free ends on the target. It maximises the sum of cosine similarities less a baseline per paired row, with affine costs subtracted for gaps. Cosine measures direction and discards magnitude. Rescale features consistently before use if their units differ. The example scores 1.5 because three pairs each contribute 1 − 0.5.

| Option | Effect |
| --- | --- |
| `--mode fit`, `global` or `local` | Fit the query, consume both series, or find the best pair of intervals. A local match may be empty. |
| `--baseline B` | Subtract B from every cosine. Default 0.5. Raising it makes weak matches less attractive. |
| `--open G --extend E` | A gap of length L costs G + (L − 1) E. Defaults 1 and 0.1. Both costs must be non-negative. |
| `--project R` | Map both series through the same random sign projection to R columns, then normalise again. R must be positive and at most the input dimension. A projected zero row requires a different projection. |
| `--band W` | Find a candidate lag, then restrict the alignment to W rows either side of it. W = 0 permits only one diagonal. An infeasible width gives a diagnostic. |
| `--symbols K` | Estimate K unit centroids with spherical e-means on both series together. Use their pairwise dot products as a substitution table. K must be between one and the total number of rows. |
| `--seed S` | Set the random seed, default 1. Projection and clustering use separate streams. |
| `--check` | Also compute the unrestricted alignment on the original columns for comparison. Allow for the extra time and traceback memory of the full search. |

When combining options, projection runs first. Lag selection uses the current unit vectors before quantisation. At each lag the program sums dot products over the overlapping rows and subtracts the baseline times the overlap length. The maximum among lags whose bands admit the required endpoints determines the centre diagonal. A positive lag places the query later in the target. This is an ungapped comparison. Long gaps, repeated patterns and varying overlap lengths can make the best lag a poor guide.

`search_score` uses the representation selected for the search. `original_score` evaluates that path again using the original vectors. With `--check`, `loss` equals the unrestricted `full_score` less `original_score`, up to round-off. `pairs` and `full_pairs` count the aligned row pairs in the two paths, excluding gaps. `shared` counts pairs with exactly the same two indices. `pair_f1` is twice the shared count divided by the sum of both pair counts, defined as one if both are empty. Tied optimal scores can give different paths.

## Checking recovered positions

Start with `--check` on a few representative pairs. In the following experiment, a sufficiently wide band preserved the full alignment. A narrower band lost three quarters of the pair agreement for a modest additional time saving.

The optional [comparison script](https://github.com/leomrtns/curupixa-apps/blob/main/apps/vector-align/compare.py) uses Python's standard library. It simulates 1,600 query rows of 128 features. The first case draws each underlying state from 16 recurring vectors. In the second case each position has a new state. Coordinates are independent standard normal draws. Each observation adds independent Gaussian noise of standard deviation 0.45. The target omits three rows every 211 positions starting at zero-based position 60, inserts 11 unrelated rows at each third and adds 20 unrelated rows at each end. Simulation seed 42 is reset for each case. Values are saved to seven significant digits in temporary files. The program uses seed 1.

```bash
# Set GNU_TIME to the GNU time executable on Linux for peak memory measurements.
python3 apps/vector-align/compare.py build/vector-align/vector-align
```

The [saved results](https://github.com/leomrtns/curupixa-apps/blob/main/apps/vector-align/comparison.tsv) give median elapsed milliseconds over three runs including file input, preparation, search and output. Each run used a single CPU on an AMD EPYC 9V74, GCC 14.2 and a static Release build. Pair F1 compares each method to the unrestricted search. The script measures the reference separately, so timings exclude `--check`.

| Search | Recurring states, ms | Pair F1 | New states, ms | Pair F1 |
| --- | ---: | ---: | ---: | ---: |
| Full | 537 | 1.000 | 492 | 1.000 |
| 32 projected columns | 194 | 1.000 | 201 | 1.000 |
| 32 symbols | 233 | 0.999 | 247 | 0.997 |
| Band radius 2 | 105 | 0.243 | 75 | 0.237 |
| Band radius 16 | 122 | 1.000 | 80 | 1.000 |
| 32 columns and radius 16 | 89 | 1.000 | 59 | 1.000 |
| 32 columns, 32 symbols and radius 16 | 126 | 0.999 | 86 | 0.984 |

The saved table also reports agreement with the simulated correspondence. On recurring states the full search reached 0.99873 against the known pairs. Several noisy observations can match the same direction. A full search optimises the specified score, so even this reference can miss the generating pairs. These two examples give no universal choice of radius or representation.

The largest peak resident memory across three runs on recurring states was 6,660 KiB for the full search, 4,356 KiB with radius 16 and 7,684 KiB with 32 symbols alone. Narrow bands reduce traceback storage. Quantisation requires additional arrays for fitting the centres and for the square table. Its preparation cost can outweigh the savings when a band has already reduced the number of comparisons.

## Implementation

The program links `curupixa::core`. [main.c](https://github.com/leomrtns/curupixa-apps/blob/main/apps/vector-align/main.c) uses `crpx_file_getline()` for input and one joined array so that both series share a transformation. Each run starts from the two files. For comparisons across many files, use a common projection or alphabet throughout if the resulting scores need to be comparable.

- [Dimensionality reduction](https://leomrtns.github.io/curupixa/#/reduction) describes `crpx_random_projection_new()` and `crpx_random_projection_transform()`.
- [Lag scores](https://leomrtns.github.io/curupixa/#/transforms) explains `crpx_cross_correlate()` and the fast Fourier transform used for long series.
- [Centroid clustering](https://leomrtns.github.io/curupixa/#/centroids) describes `crpx_centroids_fit()`, the [e-means update](https://arxiv.org/abs/2611.09501) and directional scoring.
- [Affine alignment](https://leomrtns.github.io/curupixa/#/affine) covers `crpx_affine_align()` and the [Gotoh recurrence](https://doi.org/10.1016/0022-2836(82)90398-9).
