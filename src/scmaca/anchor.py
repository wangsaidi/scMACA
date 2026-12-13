"""
anchor.py  (scMACA_v5 integration core)
=======================================
Two integration modes selected via config.INTEGRATE_MODE:

  "centroid"      -- centroid alignment only (v5 default)
  "centroid_mnn"  -- centroid alignment plus MNN cell-level refinement

Centroid alignment: place all cells in a shared coordinate system (per-batch
gene z-score -> joint PCA), compute per-meta-type anchors from confident cells,
and translate cells by the kernel-weighted displacement between matched anchors.
Batch-specific meta-types (no compatible partner) borrow displacement rigidly
from the nearest anchor. MNN refinement adds a per-cell displacement field
estimated from mutual nearest neighbors between compatible meta-types.
"""

import numpy as np
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors


# --------------------------------------------------------------------------
# Shared embedding space
# --------------------------------------------------------------------------
def shared_pca(lognorm_all, batch_idx, n_comp, seed, per_batch_zscore=True):
    X = np.asarray(lognorm_all, dtype=np.float64).copy()
    if per_batch_zscore:
        for b in np.unique(batch_idx):
            sel = batch_idx == b
            mu = X[sel].mean(axis=0)
            sd = X[sel].std(axis=0); sd[sd == 0] = 1.0
            X[sel] = (X[sel] - mu) / sd
    else:
        mu = X.mean(axis=0); sd = X.std(axis=0); sd[sd == 0] = 1.0
        X = (X - mu) / sd
    d = min(n_comp, X.shape[1], max(2, X.shape[0] - 1))
    return PCA(n_components=d, random_state=seed).fit_transform(X)


def _centroid(Z, idx, robust=True):
    return np.median(Z[idx], axis=0) if robust else Z[idx].mean(axis=0)


# --------------------------------------------------------------------------
# Memory-safe kernel smoothing (chunked; never builds an n x A x d array)
# --------------------------------------------------------------------------
def _kernel_smooth(Zq, a_pos, a_vec, sigma_scale, self_weight=0.0, self_idx=None,
                   chunk=2048, adaptive_bw=True):
    if len(a_pos) == 0:
        return np.zeros_like(Zq)
    a2 = (a_pos ** 2).sum(axis=1)

    if not adaptive_bw:
        kk = max(0, min(10, len(a_pos)) - 1)
        dks = []
        for s in range(0, len(Zq), chunk):
            blk = Zq[s:s + chunk]
            d2 = (blk ** 2).sum(1)[:, None] + a2[None, :] - 2.0 * blk @ a_pos.T
            np.maximum(d2, 0, out=d2)
            dks.append(np.sqrt(np.partition(d2, kk, axis=1)[:, kk]))
        sigma_g = float(np.median(np.concatenate(dks))) * sigma_scale
        if sigma_g <= 0 or not np.isfinite(sigma_g):
            sigma_g = 1.0

    out = np.zeros_like(Zq)
    for s in range(0, len(Zq), chunk):
        blk = Zq[s:s + chunk]
        d2 = (blk ** 2).sum(1)[:, None] + a2[None, :] - 2.0 * blk @ a_pos.T
        np.maximum(d2, 0, out=d2)
        if adaptive_bw:
            nearest = np.sqrt(d2.min(axis=1))
            med = float(np.median(nearest[np.isfinite(nearest)])) if len(nearest) else 1.0
            floor = (med if med > 0 else 1.0) * 1e-3
            sig = np.maximum(nearest, floor) * sigma_scale
            denom = (2.0 * sig ** 2)[:, None]
        else:
            denom = 2.0 * sigma_g ** 2
        Wk = np.exp(-d2 / denom) + 1e-12
        if self_weight > 0 and self_idx is not None:
            rows = np.arange(blk.shape[0])
            cols = self_idx[s:s + chunk]
            ok = cols >= 0
            Wk[rows[ok], cols[ok]] += self_weight
        Wk /= Wk.sum(axis=1, keepdims=True)
        out[s:s + chunk] = Wk @ a_vec
    return out


def _mnn_pairs(Zq, Zr, k):
    if len(Zq) < 2 or len(Zr) < 2:
        return np.array([], int), np.array([], int)
    kq, kr = min(k, len(Zr)), min(k, len(Zq))
    _, idx_qr = NearestNeighbors(n_neighbors=kq).fit(Zr).kneighbors(Zq)
    _, idx_rq = NearestNeighbors(n_neighbors=kr).fit(Zq).kneighbors(Zr)
    rsets = [set(row.tolist()) for row in idx_rq]
    qi, ri = [], []
    for q in range(len(Zq)):
        for r in idx_qr[q]:
            if q in rsets[r]:
                qi.append(q); ri.append(int(r))
    return np.asarray(qi, int), np.asarray(ri, int)


def _order_batches(node_of_cell, node_group, batch_idx, n_batches):
    groups_of = {}
    for b in range(n_batches):
        gs = set()
        for i in np.where(batch_idx == b)[0]:
            nd = node_of_cell[i]
            if nd >= 0:
                gs.add(int(node_group[nd]))
        groups_of[b] = gs
    size = {b: int((batch_idx == b).sum()) for b in range(n_batches)}
    rest = set(range(n_batches))
    first = max(rest, key=lambda b: (len(groups_of[b]), size[b]))
    order, merged = [first], set(groups_of[first])
    rest.remove(first)
    while rest:
        nxt = max(rest, key=lambda b: (len(groups_of[b] & merged), size[b]))
        order.append(nxt); merged |= groups_of[nxt]; rest.remove(nxt)
    return order, groups_of


def _resolve_order(node_of_cell, node_group, batch_idx, n_batches, cfg):
    override = getattr(cfg, "BATCH_ORDER_OVERRIDE", None)
    if override is None:
        return _order_batches(node_of_cell, node_group, batch_idx, n_batches)[0]
    order = [int(x) for x in override]
    if sorted(order) != list(range(n_batches)):
        raise ValueError("BATCH_ORDER_OVERRIDE must be a permutation of batch indices")
    return order


# --------------------------------------------------------------------------
# Main routine
# --------------------------------------------------------------------------
def anchor_align(Z, batch_idx, node_of_cell, compat, node_group, confident_mask,
                 n_batches, cfg, verbose=True, return_diagnostics=False,
                 capture_components=False):
    Zc = Z.copy()
    mode = getattr(cfg, "INTEGRATE_MODE", "centroid")
    use_mnn = (mode == "centroid_mnn")
    order = _resolve_order(node_of_cell, node_group, batch_idx, n_batches, cfg)
    diagnostics = {"mode": mode, "order": order, "rounds": []}
    components = None
    if capture_components:
        if not return_diagnostics:
            raise ValueError("capture_components requires return_diagnostics")
        components = {
            "centroid_displacement": np.zeros_like(Z),
            "mnn_displacement": np.zeros_like(Z),
            "centroid_matched_steps": np.zeros(len(Z), dtype=np.int32),
            "rigid_borrow_steps": np.zeros(len(Z), dtype=np.int32),
            "unmatched_kernel_steps": np.zeros(len(Z), dtype=np.int32),
            "unmatched_none_steps": np.zeros(len(Z), dtype=np.int32),
            "mnn_field_steps": np.zeros(len(Z), dtype=np.int32),
            "borrowed_from_node_by_round": np.full(
                (int(cfg.ANCHOR_ROUNDS), len(Z)), -1, dtype=np.int32),
        }

    rng = np.random.default_rng(cfg.SEED)

    for rd in range(int(cfg.ANCHOR_ROUNDS)):
        round_diag = {"round": rd + 1, "batches": []}
        merged = np.zeros(len(Zc), dtype=bool)
        merged[batch_idx == order[0]] = True
        for b in order[1:]:
            batch_diag = {"batch_index": int(b), "centroid_anchors": 0,
                          "mnn_anchor_cells": 0}
            cells = np.where(batch_idx == b)[0]
            b_nodes = sorted(set(int(x) for x in node_of_cell[cells] if x >= 0))

            # ---------- centroid alignment ----------
            c_pos, c_vec, nodes_used = [], [], []
            for u in b_nodes:
                q_conf = np.where((batch_idx == b) & (node_of_cell == u) & confident_mask)[0]
                if len(q_conf) == 0:
                    continue
                partners = np.where(compat[u])[0]
                r_conf = np.where(merged & confident_mask & np.isin(node_of_cell, partners))[0]
                if len(r_conf) == 0:
                    continue
                mu_q = _centroid(Zc, q_conf, cfg.ANCHOR_ROBUST_CENTROID)
                mu_r = _centroid(Zc, r_conf, cfg.ANCHOR_ROBUST_CENTROID)
                c_pos.append(mu_q); c_vec.append(mu_r - mu_q); nodes_used.append(u)
            if c_pos:
                c_pos = np.array(c_pos); c_vec = np.array(c_vec)
                batch_diag["centroid_anchors"] = int(len(c_pos))
                pos_of = {u: k for k, u in enumerate(nodes_used)}
                node_arr = node_of_cell[cells]
                is_part = np.array([int(n) in pos_of for n in node_arr])
                disp = np.zeros((len(cells), Zc.shape[1]))
                if components is not None:
                    components["centroid_matched_steps"][cells[is_part]] += 1

                # ---- compatible meta-types: kernel-weighted smoothing ----
                if is_part.any():
                    self_idx = np.array([pos_of[int(n)] for n in node_arr[is_part]])
                    if getattr(cfg, "ANCHOR_SMOOTHING", True):
                        disp[is_part] = _kernel_smooth(
                            Zc[cells[is_part]], c_pos, c_vec,
                            cfg.ANCHOR_SIGMA_SCALE,
                            self_weight=cfg.ANCHOR_SELF_WEIGHT,
                            self_idx=self_idx,
                            adaptive_bw=getattr(cfg, "ANCHOR_ADAPTIVE_BW", True))
                    else:
                        disp[is_part] = c_vec[self_idx]

                # ---- batch-specific (no compatible partner) types: rigid borrow ----
                policy = getattr(cfg, "ANCHOR_UNMATCHED_POLICY", None)
                if policy is None:
                    policy = ("rigid_borrow" if getattr(
                        cfg, "ANCHOR_SPECIFIC_RIGID_BORROW", True) else "kernel")
                if (~is_part).any() and policy == "rigid_borrow":
                    for u in np.unique(node_arr[~is_part]):
                        local = np.where(node_arr == u)[0]
                        if u >= 0:
                            mu = np.median(Zc[cells[local]], axis=0)
                            j = int(np.argmin(((c_pos - mu) ** 2).sum(axis=1)))
                            disp[local] = c_vec[j]
                            if components is not None:
                                components["borrowed_from_node_by_round"][rd, cells[local]] = nodes_used[j]
                        else:
                            blk = Zc[cells[local]]
                            d2 = ((blk[:, None, :] - c_pos[None, :, :]) ** 2).sum(axis=2)
                            disp[local] = c_vec[np.argmin(d2, axis=1)]
                            if components is not None:
                                components["borrowed_from_node_by_round"][rd, cells[local]] = np.asarray(nodes_used)[np.argmin(d2, axis=1)]
                    if components is not None:
                        components["rigid_borrow_steps"][cells[~is_part]] += 1
                elif (~is_part).any() and policy == "kernel":
                    self_idx2 = np.full((~is_part).sum(), -1)
                    disp[~is_part] = _kernel_smooth(
                        Zc[cells[~is_part]], c_pos, c_vec,
                        cfg.ANCHOR_SIGMA_SCALE, adaptive_bw=False)
                    if components is not None:
                        components["unmatched_kernel_steps"][cells[~is_part]] += 1
                elif (~is_part).any() and policy == "none":
                    if components is not None:
                        components["unmatched_none_steps"][cells[~is_part]] += 1
                elif (~is_part).any():
                    raise ValueError("Unknown ANCHOR_UNMATCHED_POLICY: %r" % policy)

                Zc[cells] += disp
                if components is not None:
                    components["centroid_displacement"][cells] += disp

            # ---------- optional: MNN cell-level refinement ----------
            if use_mnn:
                a_pos, a_vec = [], []
                for u in b_nodes:
                    q_idx = np.where((batch_idx == b) & (node_of_cell == u))[0]
                    r_idx = np.where(merged & np.isin(node_of_cell, np.where(compat[u])[0]))[0]
                    if len(q_idx) < 2 or len(r_idx) < 2:
                        continue
                    qi, ri = _mnn_pairs(Zc[q_idx], Zc[r_idx], cfg.MNN_K)
                    if len(qi) == 0:
                        continue
                    acc = {}
                    for a, c in zip(qi, ri):
                        acc.setdefault(int(a), []).append(Zc[r_idx[c]] - Zc[q_idx[a]])
                    for a, vs in acc.items():
                        a_pos.append(Zc[q_idx[a]]); a_vec.append(np.mean(vs, axis=0))
                if a_pos:
                    a_pos = np.array(a_pos); a_vec = np.array(a_vec)
                    cap = int(getattr(cfg, "MNN_MAX_ANCHORS", 2000))
                    if len(a_pos) > cap:
                        sub = rng.choice(len(a_pos), cap, replace=False)
                        a_pos, a_vec = a_pos[sub], a_vec[sub]
                    batch_diag["mnn_anchor_cells"] = int(len(a_pos))
                    shift = _kernel_smooth(Zc[cells], a_pos, a_vec, cfg.MNN_SIGMA_SCALE,
                                           adaptive_bw=getattr(cfg, "ANCHOR_ADAPTIVE_BW", True))
                    Zc[cells] += shift
                    if components is not None:
                        components["mnn_displacement"][cells] += shift
                        components["mnn_field_steps"][cells] += 1
            merged[cells] = True
            round_diag["batches"].append(batch_diag)
        diagnostics["rounds"].append(round_diag)
    if components is not None:
        diagnostics["_components"] = components
    return (Zc, diagnostics) if return_diagnostics else Zc
