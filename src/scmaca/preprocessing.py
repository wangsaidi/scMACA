"""
preprocessing.py
================
Two preprocessing routines:

1. scMC preprocessing (preprocess_scmc): filter -> library-size normalization
   -> log1p -> HVG selection. Used for SNN / Leiden / confident cells / markers.

2. DREAM preprocessing (preprocess_dream_for_k): clip negatives -> MaxAbsScaler
   -> divide by global max. Used only for cluster-number estimation, recomputed
   per batch on the raw expression matrix.
"""

import numpy as np
from sklearn.preprocessing import MaxAbsScaler


# ---------------------------------------------------------------------------
# Filtering
# ---------------------------------------------------------------------------
def filter_genes_cells(expr, min_cells_per_gene, min_genes_per_cell):
    X = expr.values
    gene_ncells = (X > 0).sum(axis=0)
    gene_mask = gene_ncells >= min_cells_per_gene
    expr = expr.loc[:, gene_mask]
    X = expr.values
    cell_ngenes = (X > 0).sum(axis=1)
    cell_mask = cell_ngenes >= min_genes_per_cell
    expr = expr.loc[cell_mask, :]
    return expr


# ---------------------------------------------------------------------------
# scMC preprocessing
# ---------------------------------------------------------------------------
def normalize_log(count_matrix, scale_factor):
    lib = count_matrix.sum(axis=1, keepdims=True)
    lib[lib == 0] = 1.0
    normed = count_matrix / lib * scale_factor
    return np.log1p(normed)


def select_hvg(lognorm, n_bins, mean_low, mean_high, disp_low, disp_high, fallback_topn):
    mean = lognorm.mean(axis=0)
    var = lognorm.var(axis=0)
    disp = np.zeros_like(mean)
    nz = mean > 0
    disp[nz] = var[nz] / mean[nz]

    with np.errstate(divide="ignore"):
        mean_bin_val = np.log1p(mean)
    bins = np.linspace(mean_bin_val.min(), mean_bin_val.max() + 1e-8, n_bins + 1)
    bin_idx = np.digitize(mean_bin_val, bins)

    norm_disp = np.zeros_like(disp)
    for b in np.unique(bin_idx):
        mask = bin_idx == b
        d = disp[mask]
        mu = d.mean()
        sd = d.std()
        if sd == 0:
            norm_disp[mask] = 0.0
        else:
            norm_disp[mask] = (d - mu) / sd

    selected = np.where(
        (mean > mean_low) & (mean < mean_high) &
        (norm_disp > disp_low) & (norm_disp < disp_high)
    )[0]

    if len(selected) < 50:
        order = np.argsort(-norm_disp)
        selected = np.sort(order[:min(fallback_topn, len(order))])
    return selected


def preprocess_scmc(expr, cfg):
    expr = filter_genes_cells(expr, cfg.MIN_CELLS_PER_GENE, cfg.MIN_GENES_PER_CELL)

    lognorm = normalize_log(expr.values.astype(np.float64), cfg.SCALE_FACTOR)

    hvg_idx = select_hvg(
        lognorm, cfg.HVG_N_BINS, cfg.HVG_MEAN_LOW, cfg.HVG_MEAN_HIGH,
        cfg.HVG_DISP_LOW, cfg.HVG_DISP_HIGH, cfg.HVG_FALLBACK_TOPN,
    )

    import pandas as pd
    genes = expr.columns.values[hvg_idx]
    lognorm_df = pd.DataFrame(lognorm[:, hvg_idx], index=expr.index, columns=genes)
    return lognorm_df


# ---------------------------------------------------------------------------
# DREAM preprocessing (cluster-number estimation only)
# ---------------------------------------------------------------------------
def preprocess_dream_for_k(raw_count, cfg):
    data = raw_count.astype(np.float64).copy()
    if cfg.DREAM_CLIP_NEGATIVE:
        data[data < 0] = 0.0
    scaler = MaxAbsScaler()
    data = scaler.fit_transform(data)
    m = np.max(data)
    if m > 0:
        data = data / m
    return data
