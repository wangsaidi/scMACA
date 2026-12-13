# Fixed-coverage partner comparison

This directory contains analysis code. The cell-level data, fitted coordinates, private manifests, workbook templates and study outputs are kept outside the public repository. The three entry points below have distinct inputs. The [public timing check](../timing/README.md) can run separately from raw public archives.

## 1. Prepare the inputs

Use Python 3.11+ and the dependencies in the repository's `pyproject.toml`. Install with `python -m pip install .` and add `openpyxl>=3.1,<4` and `lxml>=5` for the workbook step. Use assertions and a fresh destination for each command. The replay was checked with Python 3.14.4, NumPy 2.4.4, pandas 2.3.3, SciPy 1.17.1 and scikit-learn 1.8.0. The replay uses the package's anchor and matching routines without changing model code.

The source studies are [Lawlor, ERP124005](https://www.ebi.ac.uk/ena/browser/view/ERP124005) and [Vallet, GSE197658](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197658). Follow the Methods and Supplementary Table S1 for sampling, quality control and feature selection. Use the retained cells in their original order, the same metatypes and initial coordinates in all matching arms, and separate saved threshold fits with seeds 1 and 18. Raw study downloads alone do not reproduce the exact prepared archives. For an exact replay, obtain the authorised study folders and their row mappings from the authors subject to the data providers' conditions. The public code does not download or distribute them.

The optional study adapter takes four directories. Replace the relative paths with their equivalents in the local archive.

```sh
python -B paper/revision/stage.py --lawlor-fits archive/lawlor/outputs --lawlor-panel archive/lawlor/cohort_v2 --vallet-fits archive/vallet/fits --vallet-panel archive/vallet/results --out build/inputs
```

* Lawlor requires `scmaca_original_full__seed{1,18}/native_worker_output/` (threshold fit files), `pca_global__seed{1,18}/` (embedding.npy and input_axis_state.npz), and the archived cohort's cells.tsv, evaluation_metadata.csv, adt_panel.csv, adt_raw.csv and manifest.json. Use RNA from all eligible cells when fitting. For evaluation, retain annotated memory or naive CD4 and CD8 T cells from donor–run groups with at least five T cells under each of the three conditions.
* Vallet requires `seed{1,18}/` with SAMPLED_CELLS.csv, NATIVE_DIAGNOSTICS.json and coordinates.npz. Each paired capture requires its antibody archive and JSON checksum. Use the two vehicle-control arms N (unstimulated) and D (stimulated). Exclude azithromycin. Check source barcodes before joining the anonymous fit IDs.
* For each cell, the adapter divides each marker's count by the exponential of the mean log1p count across all measured antibodies, then takes log1p of the ratio. It uses the full measured panel from each study.

Alternatively, assemble the following interface directly under `build/inputs/{lawlor,vallet}/seed{1,18}/`.

| File | Required fields |
|---|---|
| effective_config.json, diagnostics.json, alignment_components.npz, embedding.csv | Standard completed scMACA threshold fit. Keep the saved ordering, assignments, candidate scores and confidence calls. |
| pooled.npz | String array cell_ids in the same order as the fit, and a numeric pooled_pca array with 50 coordinates per cell. Use pooled gene means and population SDs on the same features before fitting PCA. |
| proteins.csv | Unique cell_id from the fit, donor, run, condition, CD45RA and CCR7. Use the normalised measurements above. Conditions are Baseline, CD3_CD28 and LPS in Lawlor and N and D in Vallet. Run denotes the technical run in Lawlor and capture in Vallet. Use matching cell IDs and identical evaluation-row order across seeds. |
| hashes.json | JSON object mapping each of the six filenames above to the SHA-256 of its file bytes. The adapter writes this automatically. |

## 2. Replay matching and score the same T cells

```sh
python -B paper/revision/run.py --inputs build/inputs --out build/revision
```

The script holds the original full-model batch order fixed. M0 contains the shared input, M1 the pooled principal components and M2 the one-to-one subset of the accepted links. For each batch pair, M3 restores eligible links only between endpoints covered by M2 within that pair. It verifies equal per-pair endpoint sets and nested edges. M4 uses the original graph. Replayed M4 coordinates must agree with the saved embedding within absolute tolerance 1e-10. M3 is an experimental control. The restoration can change anchor identities and displacements as well as the number of partners.

The script uses the 30 nearest eligible references and includes boundary ties. It excludes the query donor and technical run and requires the same condition. It divides absolute errors by each marker's population standard deviation among eligible references. Each marker and technical run has equal weight within a donor. It resamples ten paired donors 10,000 times (NumPy seed 20261212), keeping the predictions fixed. The Mean rows average the two seeds within each donor before resampling. The summaries describe sensitivity to donor weights.

Outputs include graphs.csv (link counts), changes.csv (changes in coordinates, neighbourhoods and predictions), run_means.csv, donors.csv, arm_means.csv, paired_differences.csv, contrasts.csv and basal_joint.csv. Use graphs.csv with the S8 update script in [paper/tables](../tables/). The run summaries may differ in their last floating-point digits from the original database aggregation. Do not overwrite archived inputs.

## 3. Optional archived workbook checks

```sh
python -B paper/revision/rebuild.py --inputs archive/revision/inputs --layout archive/revision/layout_frozen.json --out build/rebuilt
```

This independent entry point assumes the archived `base.xlsx` and the exact source files listed in [input_hashes.json](input_hashes.json), all relative to the inputs folder. The key `base` denotes base.xlsx. Supply the matching external display template beside that folder. Missing or altered source files fail the archive check. This step checks the simulation settings for S5, reconstructs S7 from stored paired-profile ranks and recomputes S8 comparisons from the original donor errors. It does not refit the other integration methods. It produces scMACA_Supplementary_Tables.xlsx, S7_by_donor.csv and S8_by_donor.csv. The workbook is an intermediate version for the final S8 update. Review each data licence before sharing any outputs.
