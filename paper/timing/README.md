# Cost of trying a second matching rule

Install the base package from the repository root with `python -m pip install .`. The paper used Python 3.12.14, NumPy 2.5.4, pandas 3.1.0, SciPy 1.18.1, scikit-learn 1.9.1, igraph 1.0.0, leidenalg 0.12.0 and psutil 7.2.2. The package also requires threadpoolctl. Run with assertions enabled.

Download three filtered hg19 gene-barcode archives from 10x Genomics. Keep them compressed and save them in one directory with the names below. The script checks each archive by SHA-256 before opening it.

* [293t.tar.gz](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/293t/293t_filtered_gene_bc_matrices.tar.gz)
* [jurkat.tar.gz](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/jurkat/jurkat_filtered_gene_bc_matrices.tar.gz)
* [mix.tar.gz](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/jurkat%3A293t_50%3A50/jurkat%3A293t_50%3A50_filtered_gene_bc_matrices.tar.gz)

Run from the repository root. Choose a new output filename.

```sh
python -B paper/timing/bench.py --repo . --tenx inputs/10x --out build/timing.json
```

The adapter reads 293T, Jurkat and mixed cells in that order. It retains duplicate gene symbols and appends .1, .2 and so on to repeated cell barcodes across libraries before hashing. It checks the selected expression values and the ordered cell, feature and batch axes against hashes from the original timing inputs. Alternatively, `--cl inputs/CL` accepts the archived `counts.csv` (cells by genes) and `metadata.csv` (cell, batch). Never combine the two options. The result records input and source hashes, software versions, times, memory use and within-pair comparisons. The second rule computes a new batch order. The fixed-order analysis in [paper/revision](../revision/README.md) answers a separate question.

The original benchmark used scMACA commit `f007826a86ece1610e9a2f7775c913fd3c931e43`. It selects the 200 lowest SHA-256 hashes of UTF-8 cell IDs in each library, retaining count-file order and all 32,738 genes. The script stores unprocessed counts in an uncompressed NumPy archive before timing. Only batch labels accompany the expression data. Fits use seed 1, two alignment rounds and 15 mutual nearest neighbours. The initial threshold fit supplies reusable components. Its cost is recorded separately and excluded from the comparison.

* Refit loads raw counts, filters and normalises them, discovers metatypes, computes similarities and applies the repository's one-to-one routine in place of the threshold matcher. A process-local dispatch selects the control function. No source files change.
* Replay loads the saved threshold fit, recomputes the one-to-one graph and aligns the cells. Both routes derive batch order from the new graph and write their embedding to CSV. Replay also writes its standard edge and comparison records.

Each route receives one warm-up. Three measured pairs alternate execution order in fresh Windows processes with numerical thread pools limited to one thread. Wall times include reading the prepared inputs through writing the result. They exclude process launch, imports and post-run output checks. Peak working set is the operating system's lifetime maximum for each worker, including imports. Each pair must produce identical selected links, batch order and SHA-256 embedding hashes.

The test measures a second analysis on a 600-cell subset on one Windows 10 workstation (Intel Core i7-10875H, 8 cores and 16 logical processors, 128 GiB installed RAM). Timings and memory use are descriptive. The test does not estimate scaling, speed relative to other methods or performance on the full biological study.
