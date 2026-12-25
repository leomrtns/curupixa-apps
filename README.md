# Curupixá applications

This repository brings together worked examples for developers using the [Curupixá C library](https://github.com/leomrtns/curupixa). The first collection contains aligned bacterial gene families from the [OMA database](https://omabrowser.org/). The data are ready to use independently of Curupixá. This checkout contains data and documentation only.

## Explore the data

| Start here | What you can find |
| --- | --- |
| [Guide to the OMA alignments](docs/README.md) | Read an alignment, interpret its two alphabets and match proteins to genomes. |
| [Alignment catalogue](data/alignments.tsv) | Look up a family by description or identifier, compare dimensions and find the files. |
| [Genome codes](data/genomes.tsv) | Translate a FASTA prefix into a scientific name, strain and taxonomy identifiers. |

For example, search the catalogue for `HOG:F1038376`. The two rows describe the same root family in different bacterial groups. Each group has its own alignment.

## Documentation

Open the [guide](docs/README.md) directly on GitHub. To preview the same Markdown with Docsify, run this command from the repository root and open [localhost:8000](http://localhost:8000/).

```sh
python3 -m http.server 8000 --bind 127.0.0.1 --directory docs
```

The preview loads Docsify from a content delivery network. See the [Curupixá manual](https://leomrtns.github.io/curupixa/) for the library API.

## Licence

The [MIT licence](LICENSE) covers the project code. OMA and UniProt data carry their own attribution requirements. See [data sources and attribution](docs/README.md#sources-and-attribution) for CC BY 4.0 terms and exceptions.
