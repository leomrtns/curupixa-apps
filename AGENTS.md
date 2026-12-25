# Curupixá applications

Keep this as the only agent instruction file. Prefer improving existing files. Keep the hierarchy shallow and give each topic one home.

## Independent programs

Use descriptive names and give each program its own directory under `apps/`. A developer must be able to copy that directory elsewhere, configure it with CMake and build it against an installed Curupixá using only public headers and exported targets. Keep the root build optional and use it to build all programs together. Avoid dependencies on sibling applications, private headers, the library source tree and fixed data paths.

Keep command-line interfaces, workflows and interpretation here. Identify reusable methods and missing API capabilities for Curupixá. Read the relevant installed headers first. Use consistent names, two-space C indentation and comments that explain non-obvious decisions.

## Scientific behaviour

Check logical rootedness, branch lengths, multifurcations, tip mappings, alphabets and missing data where relevant. Explain assumptions and recoverable fallbacks. Check return values and route diagnostics to useful user messages. Keep machine-readable output separate from diagnostics.

Distinguish exact results from estimates and separate scoring from significance testing. Make parallelism explicit. Give each worker its own mutable workspace and random stream. Record seeds and measure correctness, time and memory on comparable inputs before retaining optimisations.

## Documentation and examples

Lead with the applications. Keep a short index and one Docsify page per program with a tested command, inputs, output interpretation, assumptions, limitations and relevant references. Show developers how to build independently and where the code uses the public API. Link to the library manual for method details.

Use plain UK English. Define terms, abbreviations, units and denominators before use. Use real headings, regular sidebar text and a blank line after tables. Reread for scientific accuracy and clarity, then verify links and examples.

Keep sample data secondary. Group files by source under `data/` with any lookup tables alongside them. Include only openly redistributable examples with attribution and terms. Select inputs for distinct test cases, verify their contents and record useful dimensions or limitations in an existing table or guide. For derived or simulated examples, record the source, purpose, transformations, parameters and any random seed alongside the example. Prefer reproducible commands to storing copies. Avoid extra manifests and per-dataset manuals.

## Verification

Test each affected application on its own and through the combined build. Check representative outputs, failure messages and compatibility with the installed API. Keep temporary checks outside the repository. Ask before system-wide changes.
