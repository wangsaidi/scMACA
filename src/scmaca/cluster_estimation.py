"""
cluster_estimation.py
=====================
Estimate the per-batch cluster number using RMT (Marchenko-Pastur) plus a
Tracy-Widom (TW) threshold.

For X of shape (n, p), standardized per feature (column):
    muTW    = (sqrt(n-1) + sqrt(p))**2
    sigmaTW = (sqrt(n-1) + sqrt(p)) * (1/sqrt(n-1) + 1/sqrt(p))**(1/3)
The number of eigenvalues above bd = q * sigmaTW + muTW is the estimated number
of signals (clusters), where q is the TW quantile constant.
"""

import numpy as np
from sklearn.preprocessing import scale


# Tracy-Widom (order 1, beta=1) upper-quantile approximations:
#   0.90 ~ 0.4501, 0.95 ~ 0.9793, 0.99 ~ 2.0234, 0.999 ~ 3.2730
TW_QUANTILES = {0.90: 0.4501, 0.95: 0.9793, 0.99: 2.0234, 0.999: 3.2730}


def estimate_k(cell_by_gene, tw_quantile=2.0234):
    X = np.asarray(cell_by_gene, dtype=np.float64)
    n, p = X.shape
    if n < 2 or p < 2:
        return 1

    Xs = scale(X, axis=0)
    Xs = np.nan_to_num(Xs, nan=0.0, posinf=0.0, neginf=0.0)

    if n <= p:
        G = Xs @ Xs.T
    else:
        G = Xs.T @ Xs

    muTW = (np.sqrt(n - 1) + np.sqrt(p)) ** 2
    sigmaTW = (np.sqrt(n - 1) + np.sqrt(p)) * (1.0 / np.sqrt(n - 1) + 1.0 / np.sqrt(p)) ** (1.0 / 3.0)

    bd = tw_quantile * sigmaTW + muTW

    evals = np.linalg.eigvalsh(G)
    k = int(np.sum(evals > bd))
    return k


def estimate_k_for_batch(dream_data, cfg):
    tw_q = getattr(cfg, "DREAM_TW_QUANTILE", 2.0234)
    k_raw = estimate_k(dream_data, tw_quantile=tw_q)
    k = min(k_raw, cfg.DREAM_K_MAX)
    k = max(k, cfg.DREAM_K_MIN)
    return k, k_raw
