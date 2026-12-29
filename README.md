# Curupixá applications

| Program | Result | Independent source directory |
| --- | --- | --- |
| [dna-tree](docs/dna-tree.md) | Infer an unrooted tree from aligned DNA with BioNJ or neighbour joining. | [apps/dna-tree](apps/dna-tree/) |
| [discrete-branches](docs/discrete-branches.md) | Search for an unrooted maximum-likelihood tree. Compare the topologies found with continuous or discrete branch lengths. | [apps/discrete-branches](apps/discrete-branches/) |
| [vector-align](docs/vector-align.md) | Find matching positions in two ordered series of vectors. Compare reduced representations with full alignment. | [apps/vector-align](apps/vector-align/) |

## Build and run

Install the [Curupixá C library](https://leomrtns.github.io/curupixa/#/build-systems) with General phylogenetics enabled for the two tree programs. Use a C17 compiler and CMake 3.16 or later. For `vector-align` alone a Core-only installation suffices. Each program page above gives a standalone build and an example.

To build all programs from this directory, set `prefix` to your Curupixá installation directory. The following commands install the programs under `local/bin`.

```bash
# Change this path if you installed the library elsewhere.
prefix="$HOME/.local"
cmake -S . -B build -DCMAKE_PREFIX_PATH="$prefix" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PWD/local"
cmake --build build --parallel
(cd build && ctest --output-on-failure)
cmake --install build
export PATH="$PWD/local/bin:$PATH"
```

See the [program and example guide](docs/README.md) for a complete analysis. To preview it with Docsify, run `python3 -m http.server 8000 --bind 127.0.0.1 --directory docs` and open [localhost:8000](http://localhost:8000/).

The [MIT licence](LICENSE) covers the code. The [data sources and terms](docs/README.md#sources-and-terms) apply to the examples.
