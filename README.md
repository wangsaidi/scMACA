# scMACA

**[Find the Python drawing code for every figure and panel](FIGURE_CODE.md)** — main Figures 2–6 and Supplementary Figures S1–S7.

scMACA integrates cell-by-gene expression matrices across batches. It constructs within-batch metatypes, matches compatible metatypes across batches and uses these matches to align cell coordinates. The implementation and the simulated example run independently of the study data.

## Install

From the root of an extracted copy or Git checkout, create a virtual environment with Python 3.12 and activate it. On Windows PowerShell, use `.venv\Scripts\Activate.ps1`. On macOS or Linux, use `source .venv/bin/activate`.

```shell
python -m venv .venv
```

After activation, use the first command for scMACA alone or the second for scMACA and the original plot and table builders. The final layout uses a separate environment.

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

This repository contains the plotting and table code. The manuscript, figure legends, cell-level records, fitted coordinates and frozen analysis inputs are stored separately. Running the paper workflows requires the matching local inputs. The simulated example above checks the software and does not reproduce the study results.

- [Panel index](FIGURE_CODE.md) maps the main and supplementary figures to Python functions.
- [Figure and table driver](reproduce.py) builds the outputs from the local analysis package.
- [Supplementary table builder](paper/tables/build.py) generates the eight worksheets from the local input records.
- [Retrieval checks](paper/audit_retrieval.py) use the separate retrieval archive.

To verify the source files in this checkout, run the following command from its root.

```shell
python verify_release.py
```

To reproduce the study outputs, use the matching local analysis package in a separate directory. Keep the saved data and manuscript text outside this checkout. The package includes its own checksums and instructions.

## Final publication layout

The [layout scripts](paper/final_layout/README.md) reproduce the spacing and captions of Figures 2–6 and Supplementary Figures 1–7. Figure 1 is maintained separately in Visio. The ten source files for this step are part of the local reproduction package and are not included in the public repository.

With the matching files under `release_assets/final_layout/`, use a separate environment for the final layout. Do not combine its PyMuPDF version with the original plot builders.

```shell
python -m pip install -r paper/final_layout/requirements.txt
python -B reproduce.py --only final-layout --out results/publication
```

## Reproduce the matching checks

* [Benchmark a second matching rule](paper/timing/README.md) from three public 10x Genomics archives. Run the two routes in fresh processes and compare their links, order and final coordinates before interpreting elapsed times. The initial fit is timed separately.
* [Replay the partner comparison](paper/revision/README.md) from the archived fits and protein records. This analysis also restores eligible links among metatypes that already had a partner. The comparison changes partner identity and anchor composition as well as link count.
* [Compare scMC with scMACA](paper/scmc_direct/README.md) on the same cells and reference pools. The scripts fit scMC from retained RNA counts and score both workflows against measured T-cell proteins. The R workflow requires the pinned scMC source and its dependencies. Study records are separate.
* [Recalculate the paired donor contrasts for S8](paper/tables/S8.md) from the extended workbook, Figure 5 induction records, graph counts and three donor-level exports from the direct comparison. The paired bootstrap resamples donors with predictions fixed.
* The full local package runs these S8 table checks automatically during `python paper/tables/build.py --out build/tables`. It uses the matching table layouts, input records, archive of table sources, graph summary and donor exports under `release_assets/scmc_direct/`. These files are separate from the public source release. The standalone S8 command accepts the donor exports via `--scmc`. See the S8 guide for input schemas and the resampling procedure.

The public timing workflow can be run from raw archives. The other checks require study inputs. A successful simulated example verifies installation only. Always use a fresh output directory.

## Documentation

- [Algorithm and input formats](docs/algorithm.md)
- [Recorded algorithm environment](environments/algorithm-original.txt)
- [Plotting environment](environments/artwork-reference.txt)
- [Attribution and data rights](docs/rights-and-citation.md)
