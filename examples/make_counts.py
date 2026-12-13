"""Create a deterministic dataset for checking the raw-count interface."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    rng = np.random.default_rng(2026)
    n_cells, n_genes = 144, 320
    batch = np.repeat(["library_A", "library_B"], n_cells // 2)
    state = np.tile(np.repeat([0, 1], n_cells // 4), 2)
    mean = np.full((n_cells, n_genes), 2.4)
    mean[state == 0, :60] *= 3
    mean[state == 1, 60:120] *= 3
    mean[batch == "library_B", 160:220] *= 1.6
    ids = pd.Index([f"cell_{i:03d}" for i in range(n_cells)], name="cell")
    genes = [f"feature_{i:03d}" for i in range(n_genes)]
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rng.poisson(mean), columns=genes, index=ids).to_csv(args.out / "counts.csv")
    pd.DataFrame({"batch": batch}, index=ids).to_csv(args.out / "metadata.csv")


if __name__ == "__main__":
    main()
