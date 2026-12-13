"""
run.py  (scMACA_v5)
===================
Single entry point: run_scmaca(expr_df, meta_df, cfg, preprocessed=False).

  preprocessed=False (default): expr_df is the raw count matrix (cell x gene);
      the pipeline runs filtering -> library-size normalization -> log1p -> HVG.
  preprocessed=True           : expr_df is already preprocessed
      (normalize + log1p + HVG selected); the pipeline uses it directly.
"""

import numpy as np
import pandas as pd

from .config import config as default_config
from scmaca import preprocessing as pp
from scmaca import snn as snn_mod
from scmaca import cluster_estimation as ce
from scmaca import clustering as cl
from scmaca import metatype as mtp
from scmaca import markers as mk
from scmaca import matching as mt
from scmaca import anchor as anc


def run_scmaca(expr_df, meta_df, cfg=None, preprocessed=False,
               return_diagnostics=False, return_artifacts=False):
    if return_artifacts and not return_diagnostics:
        raise ValueError("return_artifacts requires return_diagnostics")
    if cfg is None:
        cfg = default_config

    import random
    np.random.seed(cfg.SEED); random.seed(cfg.SEED)

    common = [c for c in expr_df.index if c in set(meta_df.index)]
    expr_df, meta_df = expr_df.loc[common], meta_df.loc[common]

    # ================= A. Preprocessing =================
    if preprocessed:
        lognorm_df = expr_df.astype(np.float64)
        kest_df = lognorm_df
    else:
        raw_df = expr_df.copy()
        lognorm_df = pp.preprocess_scmc(expr_df, cfg)
        kest_df = raw_df.loc[lognorm_df.index]

    kept = lognorm_df.index.values
    meta_df = meta_df.loc[kept]
    kest_df = kest_df.loc[kept]
    batches = meta_df[cfg.BATCH_COLUMN].astype(str).values

    bnames = sorted(set(batches))
    bidx = np.array([bnames.index(b) for b in batches])
    cell_cluster = np.full(len(kept), -1, dtype=int)
    cell_meta = np.full(len(kept), -1, dtype=int)
    cell_conf = np.zeros(len(kept), dtype=bool)
    batch_infos = []

    # ================= B. Per-batch structure discovery =================
    for bi, bname in enumerate(bnames):
        sel = np.where(batches == bname)[0]
        X = lognorm_df.values[sel]

        snn, _ = snn_mod.build_snn(X, cfg.PCA_N_COMPONENTS, cfg.KNN_K, cfg.SNN_PRUNE, cfg.SEED)
        CM, nclu = snn_mod.multi_resolution_consensus(snn, cfg.LEIDEN_RESOLUTIONS, cfg.SEED)

        kdata = pp.preprocess_dream_for_k(kest_df.values[sel].astype(np.float64), cfg)
        k_est, k_raw = ce.estimate_k_for_batch(kdata, cfg)
        info = [c for c in nclu if c > 1]
        lo, hi = cfg.DREAM_K_MIN, cfg.DREAM_K_MAX
        if info:
            if cfg.K_FLOOR_FROM_STRUCTURE:
                lo = int(np.median(info))
            if cfg.K_CEIL_FROM_STRUCTURE:
                hi = min(cfg.DREAM_K_MAX, int(max(info)) + cfg.K_CEIL_MARGIN)
        lo = int(np.clip(lo, cfg.DREAM_K_MIN, cfg.DREAM_K_MAX))
        hi = int(np.clip(hi, lo, cfg.DREAM_K_MAX))
        k_est = int(np.clip(k_est, lo, hi))

        labels = cl.hierarchical_on_consensus(CM, k_est, cfg.HC_LINKAGE)
        if cfg.MERGE_SMALL_CLUSTERS:
            labels = cl.merge_small_clusters(CM, labels, cfg.MIN_CLUSTER_SIZE, True, "[%s]" % bname)
        n_clu = len(np.unique(labels))

        if getattr(cfg, "CONFIDENT_USE_ALL", False):
            conf_mask = np.ones(len(labels), dtype=bool)
        else:
            conf_mask = cl.identify_confident_cells(
                snn, labels, cfg.CONFIDENT_QUANTILE,
                cfg.MIN_CLUSTER_SIZE, cfg.MIN_CONFIDENT)
        ci = np.where(conf_mask)[0]
        conf_expr, conf_labels = X[ci], labels[ci]

        if getattr(cfg, "META_MERGE", True):
            mres = mtp.build_meta_types(conf_expr, conf_labels, cfg)
            meta_map, members = mres["meta"], mres["members"]
        else:
            meta_map = {int(c): int(c) for c in np.unique(labels)}
            members = {int(c): [int(c)] for c in np.unique(labels)}
        n_meta = len(members)

        conf_meta = np.array([meta_map[int(c)] for c in conf_labels])
        meta_markers = mk.find_markers(conf_expr, conf_meta, cfg)

        cell_cluster[sel] = labels
        cell_meta[sel] = np.array([meta_map[int(c)] for c in labels])
        cell_conf[sel] = conf_mask

        batch_infos.append({"name": bname, "confident_expr": conf_expr,
                            "confident_meta": conf_meta, "meta_markers": meta_markers,
                            "n_cells": int(len(sel)), "n_clusters": int(n_clu),
                            "n_meta": int(n_meta), "n_confident": int(conf_mask.sum()),
                            "k_raw": int(k_raw), "k_used": int(k_est)})

    # ================= C. Cross-batch compatibility whitelist =================
    result = mt.build_anchor_groups(batch_infos, cfg, return_decisions=return_diagnostics)
    nodes, node_index, W, compat, node_group, n_groups = result[:6]
    candidate_pairs = result[6] if return_diagnostics else None

    node_of_cell = np.array([node_index.get((int(bidx[i]), int(cell_meta[i])), -1)
                             for i in range(len(kept))], dtype=int)
    group_of_node = np.array([node_group[nd] for nd in nodes], dtype=int)

    # ================= D. Integration =================
    Z = anc.shared_pca(lognorm_df.values, bidx, cfg.ANCHOR_PCA_DIM, cfg.SEED,
                       cfg.ANCHOR_PER_BATCH_ZSCORE)
    anchor_conf = np.ones(len(kept), dtype=bool) if getattr(cfg, "ANCHOR_USE_ALL_CELLS", False) else cell_conf
    aligned = anc.anchor_align(
        Z, bidx, node_of_cell, compat, group_of_node, anchor_conf,
        len(bnames), cfg, verbose=False, return_diagnostics=return_diagnostics,
        capture_components=return_artifacts)
    if return_diagnostics:
        Zc, alignment_diag = aligned
    else:
        Zc = aligned

    cols = [cfg.EMBED_COL_PREFIX + str(i + 1) for i in range(Zc.shape[1])]
    embed_df = pd.DataFrame(Zc, index=kept, columns=cols)

    if not return_diagnostics:
        return embed_df
    diagnostics = {
        "schema_version": "2.0_prospective_complete_candidates",
        "batch_name_to_index": {name: int(i) for i, name in enumerate(bnames)},
        "batches": [{k: v for k, v in info.items()
                     if k not in {"confident_expr", "confident_meta", "meta_markers"}}
                    for info in batch_infos],
        "n_cells": int(len(kept)), "n_genes_after_preprocessing": int(lognorm_df.shape[1]),
        "n_nodes": int(len(nodes)), "n_compat_edges": int(np.triu(compat, 1).sum()),
        "n_anchor_groups": int(n_groups), "alignment": alignment_diag,
        "cell_assignments": [
            {"cell_id": str(kept[i]), "batch": str(batches[i]),
             "metatype": int(cell_meta[i]), "node": int(node_of_cell[i]),
             "cluster": int(cell_cluster[i]),
             "confident": bool(cell_conf[i]),
             "anchor_confident": bool(anchor_conf[i])}
            for i in range(len(kept))
        ],
        "compatibility_edges": [
            {"node_i": int(i), "node_j": int(j),
             "batch_i": int(nodes[i][0]), "metatype_i": int(nodes[i][1]),
             "batch_j": int(nodes[j][0]), "metatype_j": int(nodes[j][1]),
             "similarity": float(W[i, j])}
            for i in range(len(nodes)) for j in range(i + 1, len(nodes))
            if compat[i, j]
        ],
        "nodes": [
            {"node": int(i), "batch_index": int(nd[0]),
             "batch": bnames[int(nd[0])], "metatype": int(nd[1]),
             "anchor_group": int(node_group[nd]),
             "n_cells": int((node_of_cell == i).sum()),
             "n_confident": int(((node_of_cell == i) & cell_conf).sum()),
             "n_anchor_confident": int(((node_of_cell == i) & anchor_conf).sum())}
            for i, nd in enumerate(nodes)
        ],
        "candidate_pairs": candidate_pairs,
        "matching_parameters": mt._resolve_match_params(cfg),
        "matching_policy": getattr(cfg, "MATCH_POLICY", "threshold"),
    }
    if return_artifacts:
        components = diagnostics["alignment"].pop("_components")
        components.update({"shared_pca": Z, "cell_ids": np.asarray(kept, dtype=str),
                           "gene_ids": np.asarray(lognorm_df.columns, dtype=str)})
        diagnostics["array_artifacts"] = "alignment_components.npz"
        return embed_df, diagnostics, components
    return embed_df, diagnostics
