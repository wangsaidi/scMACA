# scMACA

**[Find the Python drawing code for every figure and panel](FIGURE_CODE.md)** — main Figures 2–6 and Supplementary Figures S1–S7.

scMACA integrates cell-by-gene expression matrices across batches. It constructs within-batch metatypes, matches compatible metatypes across batches and uses these matches to align cell coordinates. The implementation and the simulated example run independently of the study data.

## Install

From the root of an extracted copy or Git checkout, create a virtual environment with Python 3.12 and activate it. On Windows PowerShell, use `.venv\Scripts\Activate.ps1`. On macOS or Linux, use `source .venv/bin/activate`.

```shell
python -m venv .venv
```

After activation, use the first command for scMACA alone or the second for both scMACA and the paper workflows.

```shell
python -m pip install .
python -m pip install ".[paper]"
```

## Run the algorithm

```shell
python examples/make_counts.py --out results/example-data
scmaca --expr results/example-data/counts.csv --meta results/example-data/metadata.csv --overrides examples/seed1.json --output-dir results/example-fit
scmaca-matching-control --fit results/example-fit --out results/example-control
```

The example contains 144 simulated cells in two batches. Supply a numeric cell-by-gene CSV and a metadata CSV with matching cell IDs in the first column and a `batch` column. The fit writes coordinates for retained cells, metatype assignments and links, an effective configuration and the components required to replay alignment. Use a fresh output directory for each fit. See [the algorithm guide](docs/algorithm.md) for the Python API, input conventions, settings, output files and the fixed-input control.

## Study workflows

This private checkout contains the plotting and table code. The manuscript, figure legends, cell-level records, fitted coordinates and frozen analysis inputs are stored separately. Running the paper workflows requires the matching local inputs. The simulated example above checks the software and does not reproduce the study results.

- [Panel index](FIGURE_CODE.md) maps the main and supplementary figures to Python functions.
- [Figure and table driver](reproduce.py) builds the outputs from the local analysis package.
- [Supplementary table builder](paper/tables/build.py) generates the eight worksheets from the local input records.
- [Retrieval checks](paper/audit_retrieval.py) use the separate retrieval archive.

To verify the source files in this checkout, run the following command from its root.

```shell
python verify_release.py
```

To reproduce the study outputs, use the matching local analysis package in a separate directory. Keep the saved data and manuscript text outside this checkout. The package includes its own checksums and instructions.

## Documentation

- [Algorithm and input formats](docs/algorithm.md)
- [Recorded algorithm environment](environments/algorithm-original.txt)
- [Plotting environment](environments/artwork-reference.txt)
- [Attribution and data rights](docs/rights-and-citation.md)
