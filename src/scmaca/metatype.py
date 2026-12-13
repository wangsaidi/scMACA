"""
metatype.py  (scMACA_v4)
========================
Merge over-split clusters within a batch that are actually the same cell type
into meta-types, using effect-size DE rather than p-values.

    A gene j counts as DE when: |logFC_j| >= DE_LOGFC and |Cohen's d_j| >= DE_COHEN

Merging is iterative-agglomerative: repeatedly find the pair of meta-types with
the fewest DE genes, and if that count is below MIN_DE, merge them and recompute,
until every pair has at least MIN_DE DE genes.
"""

import numpy as np


def _moments(expr, labels, groups):
    M, V, N = [], [], []
    for gset in groups:
        sel = np.isin(labels, list(gset))
        x = expr[sel]
        M.append(x.mean(axis=0))
        V.append(x.var(axis=0, ddof=1) if x.shape[0] > 1 else np.zeros(expr.shape[1]))
        N.append(int(x.shape[0]))
    return np.array(M), np.array(V), np.array(N)


def de_count(m1, v1, m2, v2, cfg):
    logfc = m1 - m2
    pooled = np.sqrt((v1 + v2) / 2.0)
    pooled = np.where(pooled <= 1e-8, 1e-8, pooled)
    d = logfc / pooled
    de = (np.abs(logfc) >= cfg.DE_LOGFC) & (np.abs(d) >= cfg.DE_COHEN)
    return int(de.sum()), de


def build_meta_types(conf_expr, conf_labels, cfg):
    clusters = [int(c) for c in np.unique(conf_labels)]
    groups = [{c} for c in clusters]

    while len(groups) > 1:
        M, V, N = _moments(conf_expr, conf_labels, groups)
        K = len(groups)
        best = None
        for i in range(K):
            for j in range(i + 1, K):
                cnt, _ = de_count(M[i], V[i], M[j], V[j], cfg)
                if best is None or cnt < best[0]:
                    best = (cnt, i, j)
        if best is None or best[0] >= cfg.META_MIN_DE:
            break
        _, i, j = best
        groups[i] = groups[i] | groups[j]
        groups.pop(j)

    M, V, N = _moments(conf_expr, conf_labels, groups)
    K = len(groups)
    nDE = np.zeros((K, K), dtype=int)
    disc = np.zeros(conf_expr.shape[1], dtype=bool)
    for i in range(K):
        for j in range(i + 1, K):
            cnt, mask = de_count(M[i], V[i], M[j], V[j], cfg)
            nDE[i, j] = nDE[j, i] = cnt
            if cnt >= cfg.META_MIN_DE:
                disc |= mask

    meta, members = {}, {}
    for mi, gset in enumerate(groups):
        members[mi] = sorted(gset)
        for c in gset:
            meta[int(c)] = mi
    return {"meta": meta, "members": members, "nDE": nDE, "disc_genes": disc,
            "M": M, "N": N}
