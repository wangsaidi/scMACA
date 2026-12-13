"""
markers.py  (scMACA_v4)
=======================
Find markers at the meta-type level using confident cells:
  positives = all confident cells of meta-type m; controls = confident cells of
  the other meta-types.
  Filters: logFC > MARKER_LOGFC, expressed fraction > MARKER_MIN_PCT,
  one-sided Wilcoxon p < MARKER_PVAL, up-regulated only.
"""

import numpy as np
from scipy.stats import mannwhitneyu


def find_markers(conf_expr, conf_meta, cfg):
    metas = [int(m) for m in np.unique(conf_meta)]
    out = {}
    for m in metas:
        in_mask = conf_meta == m
        out_mask = ~in_mask
        if in_mask.sum() < 3 or out_mask.sum() < 3:
            out[m] = set()
            continue
        g_in, g_out = conf_expr[in_mask], conf_expr[out_mask]
        logfc = g_in.mean(axis=0) - g_out.mean(axis=0)
        pct_in = (g_in > 0).mean(axis=0)
        cand = np.where((logfc > cfg.MARKER_LOGFC) & (pct_in > cfg.MARKER_MIN_PCT))[0]
        sel = set()
        for gi in cand:
            a, b = g_in[:, gi], g_out[:, gi]
            if np.all(a == a[0]) and np.all(b == b[0]):
                continue
            try:
                _, p = mannwhitneyu(a, b, alternative="greater")
            except ValueError:
                continue
            if p < cfg.MARKER_PVAL:
                sel.add(int(gi))
        out[m] = sel
    return out
