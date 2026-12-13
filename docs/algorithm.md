# Running scMACA

## Inputs

Provide a CSV of cells (rows) by genes (columns) and a metadata CSV keyed by the same cell IDs. Both files have a header and an index in the first column. Use unique identifiers, finite numeric values and a nonmissing batch assignment. The CLI aligns metadata to the expression index and passes only the batch column to the fit. Use stable alphanumeric cell IDs. Use `--transpose-expr` for a genes-by-cells CSV. Raw counts are the default. The dense implementation materialises pairwise matrices within each batch; memory depends strongly on the largest batch.

Use `--preprocessed` only for an already filtered and transformed matrix in the input space you intend to analyse. It bypasses raw-count preprocessing, and cluster-number estimation then uses the supplied values. Keep raw counts, gene activity, processed expression and low-dimensional embeddings clearly identified. For Figure 6a,b, the ten-source Human Immune fit used processed X from scIB Figshare v8 and the nine-source UMI fit used the deposited count layer. An earlier 2,000-feature CSV has unresolved raw-count provenance.

## Python API

```python
import pandas as pd
from scmaca import run_scmaca
from scmaca.config import Config

expression = pd.read_csv("results/example-data/counts.csv", index_col=0)
metadata = pd.read_csv("results/example-data/metadata.csv", index_col=0)
assert expression.index.is_unique and metadata.index.is_unique
assert set(expression.index) == set(metadata.index)
batch = metadata.loc[expression.index, ["batch"]]
cfg = Config()
cfg.SEED = 1
coordinates, diagnostics, components = run_scmaca(
    expression, batch, cfg, return_diagnostics=True, return_artifacts=True
)
```

Without the two return flags the function returns only the coordinate DataFrame. Component arrays require diagnostics. Each retained cell keeps its original ID. Use the CLI when you need validation, configuration export and a record of the run.

## Native workflow and parameters

| Operation | Implementation | Relevant defaults |
|---|---|---|
| Raw-count preprocessing | `preprocessing.py` | Filter genes seen in at least three cells and cells with at least 200 detected genes, normalise to 10,000, log-transform and select variable genes. |
| Within-batch structure | `snn.py`, `cluster_estimation.py`, `clustering.py` | Construct an SNN graph from within-batch PCs. Use repeated Leiden partitions, average-linkage consensus clustering and a bounded eigenvalue-based cluster count. |
| Metatype profiles | `metatype.py`, `markers.py` | Identify confident cells and merge clusters using differential-expression thresholds. |
| Cross-batch matching | `matching.py` | In the standard configuration, apply the Pearson cutoff 0.3 and the relative cutoff 0.6 against each endpoint's best score in the other batch. Each metatype may retain multiple partners. |
| Coordinate alignment | `anchor.py` | Start from up to 50 shared PCs after within-batch scaling. The full mode (`centroid_mnn`) uses centroid shifts and mutual nearest-neighbour refinement, with `MNN_K=15`. The `centroid` mode omits the latter step. |

The frozen default seed is 18. The paired manuscript comparisons report seeds 1 and 18. The native blood and marrow cross-assay experiments used the standard configuration with `CROSS_MODAL=False`. The alternative cross-modal branch changes the matching parameters. If the graph has no accepted links, the manuscript's native blood and marrow fits retain their starting coordinates. The settings of certain older archived embeddings, including those rescored in Figure 6c, were not recorded.

To record the complete defaults without fitting:

```shell
scmaca --export-default-only --output-dir results/defaults
```

Use a JSON object of uppercase keys from [config.py](../src/scmaca/config.py) for overrides, for example `{"SEED": 18, "INTEGRATE_MODE": "centroid"}`. Use an official Leiden installation for comparisons with the manuscript; the historical implementation contains a fallback graph partitioner.

## Fit outputs

| File | Contents |
|---|---|
| `embedding.csv` | Retained cell IDs and integrated coordinates. |
| `diagnostics.json` | Cell assignments, metatype nodes, candidate and accepted links, fitting order and alignment diagnostics. |
| `alignment_components.npz` | Shared starting PCs, cell and gene IDs and numerical alignment components. |
| `effective_config.json` | Effective settings for this fit. Unbounded thresholds are stored as JSON strings. |
| `manifest.json`, `run.log` | Completion status, dimensions, input/output hashes, versions, local execution arguments and runtime measurements. |

## Fixed-input one-to-one control

`scmaca-matching-control` reads a completed multiple-partner fit and reuses its cells, PCs, confident-cell masks, metatypes and candidate scores. It checks that those scores reproduce the recorded threshold graph. Within each pair of batches, the control then selects a maximum-total-weight one-to-one subset of the eligible positive links, with dummy assignments allowing unmatched nodes. The fit does not use evaluation labels.

```shell
scmaca-matching-control --fit results/example-fit --out results/example-control
scmaca-matching-control --fit results/example-fit --out results/example-fixed-order --keep-batch-order
```

The first command lets the restricted graph determine the alignment order, as in the primary cell-line comparison. The second holds the threshold order fixed, as in the Vallet matching comparison. Outputs are the replayed coordinates, the threshold-edge ledger with one-to-one decisions and the comparison summary. Genotype scoring and protein readouts also require the corresponding study labels or measurements.

## Source identity

The source files were checked against the per-file digests from the frozen fit snapshot. The native algorithm differs from that snapshot only in the package-relative configuration import in `run.py`. The CLI is adapted for installation, and the fixed-input comparator imports the archived comparison function separately. The original comparison-module digest and native module digests are in [algorithm_source.json](algorithm_source.json). Direct dependency versions for the native marrow fits are in [algorithm-original.txt](../environments/algorithm-original.txt).
