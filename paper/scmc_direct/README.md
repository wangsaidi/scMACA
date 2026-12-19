# Direct scMC comparison

This is a separate comparator for Supplementary Table S8. It uses the same retained RNA cells as the original scMACA fits. The two workflows keep their own preprocessing, feature selection and embedding dimensions (40 for scMC, 50 for scMACA). The comparison cannot identify the effect of changing only the number of matching partners.

## Requirements

Run from the repository root with assertions enabled. Install the Python dependencies as in the [partner replay](../revision/README.md). The study implementation used Python 3.14, NumPy 2.3.5, SciPy 1.16.3, pandas 2.3.3, R 4.6.0, Matrix 1.7-5, Seurat 5.6.0, SeuratObject 5.4.0, scMC 1.0.0 and RSpectra 0.16-2. Provide a compatible Leiden backend for Seurat algorithm 4. Use a UTF-8 locale supported on the host when working with non-ASCII paths. Ensure that the R package library is available to Rscript with the --vanilla option.

Install the upstream dependencies according to [scMC](https://github.com/amsszlh/scMC/tree/40908ae90fc153c2ba270c8da46fe70068c146e5). Use its pinned source and matching installed package. The fitting driver checks the SHA-256 digest of R/modeling.R after normalising line endings. It does not patch the installed package.

```sh
git clone https://github.com/amsszlh/scMC.git vendor/scMC
git -C vendor/scMC checkout 40908ae90fc153c2ba270c8da46fe70068c146e5
R CMD INSTALL vendor/scMC
python -B paper/scmc_direct/test_direct.py
```

The small tests cover a tied neighbour, donor averaging and the explicit projection, including an R solve if Rscript is on PATH. They use synthetic arrays only.

## Inputs

The original studies are [Lawlor, ERP124005](https://www.ebi.ac.uk/ena/browser/view/ERP124005) and [Vallet, GSE197658](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197658). The scripts expect the authorised study archives and their retained cell mappings, which are separate from the public code. Raw downloads alone cannot reconstruct those mappings. Keep inputs and derived files outside version control.

1. Use the [study adapter](../revision/README.md) to construct build/inputs for both seeds. It supplies saved scMACA fits and normalised CD45RA and CCR7 measurements. Donor, run and condition are used at scoring only.
2. In archive/rna/lawlor and archive/rna/vallet, provide counts.npz (a SciPy sparse matrix of nonnegative integer RNA counts, cells by genes) and cells.csv (columns fit_id and batch, in exactly the same cell order). Start with the complete retained RNA populations, including cells outside the protein evaluation. Keep identical gene order across batches. Use the same anonymous fit IDs and batch labels as the saved scMACA assignments. Lawlor has 16,382 PBMCs from ten runs and Vallet has 9,737 T cells from twenty captures. Do not supply variable-gene subsets or protein measurements in these matrices.
3. For Vallet, supply archive/cd25.csv with unique fit_id and CD25 columns covering all retained cells. Map the antibody counts through the same barcode and retained cell table as the study adapter. For each cell, divide the CD25 count by exp(mean(log1p(count))) over all 24 antibody counts in that cell, then take log1p. Store full precision. The two vehicle-control cultures are N (unstimulated) and D (stimulated).

## Fit and score

Use fresh destinations. Four workers run the two studies at seeds 1 and 18 in parallel. Reduce --workers if memory is limited. Use --rscript to select a specific Rscript executable.

```sh
python -B paper/scmc_direct/prepare.py --inputs archive/rna --out build/rna
python -B paper/scmc_direct/fit.py --rna build/rna --source vendor/scMC --out build/scmc --workers 4
python -B paper/scmc_direct/score.py --inputs build/inputs --fits build/scmc --cd25 archive/cd25.csv --out build/direct --workers 4
```

The R fit reads RNA count blocks and surrogate cell identifiers. The compatibility function verifies that the layer getter returns the same data as the legacy Seurat slot. Each Leiden call uses the requested seed. Other Seurat settings, including its internal PCA seed, keep their defaults. After scMC estimates technical variation, the driver centres X and Y and forms the symmetric operator Xᵀ(I − YYᵀ)X once at λ = 1. RSpectra requests the 40 largest algebraic eigenvalues. If fewer than 40 converge, the solver discards that solution and repeats with the same seed and an iteration limit of 5,000 instead of 1,000. A second shortfall stops the run. A separate LAPACK calculation checks eigenvalues and distances for 256 query cells against all cells in the fit. Coordinate signs do not affect these distances.

The fit directory retains session metadata, Leiden traces, numerical intermediates, solver records, audit.json and embedding.npz for each study and seed. A saved fit can be scored directly using its embedding.npz with string arrays fit_id and batch and a finite float64 matrix Z. The scorer joins by fit ID, checks batch assignments and replays all five controls using the [fixed-coverage code](../revision/run.py).

## Reading the output

The scorer transfers the mean protein signal of the nearest 30 eligible cells in Euclidean distance, including boundary ties. All donors contribute RNA. Reference proteins always come from other donors. Seeds are repeated fits of the same donors.

- joint/donors.csv contains donor errors for CD45RA and CCR7 within each condition. References are eligible T cells from the same culture condition and a different donor. In Lawlor, both queries and references are naive or memory CD4 and CD8 T cells from eligible donor–run groups. They must come from different sequencing runs. The wider PBMC pool used for the separate Lawlor CD25/CD69 analysis does not apply here. Each Vallet capture belongs to a single donor, so donor exclusion already removes that capture. Each absolute error is divided by the marker's population standard deviation across the eligible references. Runs within a donor and the two markers receive equal weight. The primary joint comparisons use Baseline for Lawlor and N for Vallet. The exploratory comparisons use CD3_CD28 and LPS for Lawlor and D for Vallet. All five comparisons use the original fits. These conditions are distinct from the CD25 induction endpoint.
- cd25/donors.csv contains the absolute error of each donor's predicted change from N to D. Both cultures are eligible in donor_excluded. Only the query culture is eligible in donor_excluded_culture_matched.
- diagnostics/culture_checks.csv records an exploratory check of the fraction of neighbours from the same culture in the mixed pool. Average within a query first, then weight cultures, donors and seeds equally.
- contrasts.csv reports full scMACA minus scMC for each seed and the mean of the two errors within each donor. Negative values favour scMACA. The 95% paired intervals use 10,000 donor resamples with predictions fixed. The random seeds are 20261212 for the joint and individual marker errors and 20261208 for CD25. These intervals describe sensitivity to donor weights.

Pass the output directory of score.py (`--scmc build/direct` in this example) to the [S8 update](../tables/S8.md). The update reads the three donor and diagnostic tables. For the final page also pass the fixed-candidate link audit with `--stability build/stability/summary.csv` as described in the S8 guide. Do not commit the output directory.
