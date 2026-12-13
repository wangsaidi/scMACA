"""
matching.py  (scMACA_v6)
========================
Cross-batch matching: decide whether two meta-types from different batches are the
same cell type, producing the compatibility whitelist. Only meta-type pairs on the
whitelist may exchange information during integration.

The similarity uses either same-modality parameters (CROSS_MODAL=False, equivalent
to v5) or cross-modality parameters (CROSS_MODAL=True), selected via
_resolve_match_params. Cross-modality options include Spearman rank correlation,
taking the max of two centerings, an informative-gene subset, and a reciprocal
best-hit (RBH) rescue.
"""

import numpy as np


def _resolve_match_params(cfg):
    cross = bool(getattr(cfg, "CROSS_MODAL", False))
    if cross:
        return dict(
            method=getattr(cfg, "CM_SIM_METHOD", "spearman"),
            use_max=getattr(cfg, "CM_SIM_MAX_TWO_CENTERINGS", True),
            gene_frac=getattr(cfg, "CM_SIM_TOP_GENE_FRAC", 0.5),
            rbh=getattr(cfg, "CM_RBH_RESCUE", True),
            sim_cutoff=getattr(cfg, "CM_SIM_CUTOFF", 0.10),
            sim_rel=getattr(cfg, "CM_SIM_REL", 0.4),
            rbh_floor=getattr(cfg, "CM_SIM_CUTOFF_RBH", 0.05),
            centering=getattr(cfg, "CM_SIM_CENTERING", "max"),
        )
    return dict(
        method=getattr(cfg, "SIM_METHOD", "pearson"),
        use_max=getattr(cfg, "SIM_MAX_TWO_CENTERINGS", False),
        gene_frac=getattr(cfg, "SIM_TOP_GENE_FRAC", 1.0),
        rbh=getattr(cfg, "RBH_RESCUE", False),
        sim_cutoff=getattr(cfg, "SIM_CUTOFF", 0.10),
        sim_rel=getattr(cfg, "SIM_REL", 0.4),
        rbh_floor=getattr(cfg, "SIM_CUTOFF_RBH", 0.05),
        centering=getattr(cfg, "SIM_CENTERING", "global"),
    )


def build_nodes(batch_infos):
    nodes, prof, mk, bidx, ncell = [], [], [], [], []
    for bi, info in enumerate(batch_infos):
        expr = info["confident_expr"]
        cmeta = np.asarray(info["confident_meta"])
        for m in sorted(np.unique(cmeta)):
            idx = np.where(cmeta == m)[0]
            nodes.append((bi, int(m)))
            prof.append(expr[idx].mean(axis=0))
            mk.append(info["meta_markers"].get(int(m), set()))
            bidx.append(bi)
            ncell.append(len(idx))
    return nodes, np.array(prof), mk, np.array(bidx), np.array(ncell)


def _rankdata_rows(A):
    A = np.asarray(A, dtype=np.float64)
    order = np.argsort(A, axis=1, kind="mergesort")
    ranks = np.empty_like(order, dtype=np.float64)
    n, p = A.shape
    ar = np.arange(p, dtype=np.float64)
    rows = np.arange(n)[:, None]
    ranks[rows, order] = ar[None, :]
    for i in range(n):
        row = A[i]
        so = order[i]
        sv = row[so]
        j = 0
        while j < p:
            k = j
            while k + 1 < p and sv[k + 1] == sv[j]:
                k += 1
            if k > j:
                avg = (j + k) / 2.0
                ranks[i, so[j:k + 1]] = avg
            j = k + 1
    return ranks


def _corr(C, method="pearson"):
    if method == "spearman":
        C = _rankdata_rows(C)
    Z = C - C.mean(axis=1, keepdims=True)
    sd = Z.std(axis=1, keepdims=True); sd[sd == 0] = 1.0
    Z = Z / sd
    return (Z @ Z.T) / C.shape[1]


def _select_informative_genes(C_glob, frac):
    p = C_glob.shape[1]
    if frac is None or frac >= 1.0 or p < 50:
        return np.arange(p)
    v = C_glob.var(axis=0)
    keep_n = max(50, int(round(p * float(frac))))
    if keep_n >= p:
        return np.arange(p)
    idx = np.argsort(-v)[:keep_n]
    return np.sort(idx)


def similarity_matrix(prof, markers, bidx, cfg):
    P = _resolve_match_params(cfg)
    method, use_max, gene_frac = P["method"], P["use_max"], P["gene_frac"]

    batches = np.unique(bidx)
    bmean = np.array([prof[bidx == b].mean(axis=0) for b in batches])
    bpos = {int(b): k for k, b in enumerate(batches)}

    C_glob = prof - bmean.mean(axis=0)
    C_within = prof - np.array([bmean[bpos[int(b)]] for b in bidx])

    gi = _select_informative_genes(C_glob, gene_frac)
    if len(gi) < C_glob.shape[1]:
        C_glob = C_glob[:, gi]
        C_within = C_within[:, gi]

    S_glob = _corr(C_glob, method)
    S_within = _corr(C_within, method)
    centering = P.get("centering")
    if centering is None:
        centering = "max" if use_max else "global"
    if centering == "global":
        S = S_glob
    elif centering == "within":
        S = S_within
    elif centering == "max":
        S = np.maximum(S_glob, S_within)
    else:
        raise ValueError("Unknown centering mode: %r" % centering)

    n = len(prof)
    W = np.full((n, n), -np.inf)
    for i in range(n):
        for j in range(i + 1, n):
            if bidx[i] == bidx[j]:
                continue
            mi, mj = markers[i], markers[j]
            ov = 0.0 if (not mi or not mj) else len(mi & mj) / min(len(mi), len(mj))
            W[i, j] = W[j, i] = float(S[i, j]) + cfg.MARKER_BONUS * ov
    return W


def compat_matrix(W, bidx, cfg, return_decisions=False):
    P = _resolve_match_params(cfg)
    n = W.shape[0]
    batches = np.unique(bidx)
    pos = {int(b): k for k, b in enumerate(batches)}

    best = np.full((n, len(batches)), -np.inf)
    argbest = np.full((n, len(batches)), -1, dtype=int)
    for i in range(n):
        for b in batches:
            if b == bidx[i]:
                continue
            cand = np.where(bidx == b)[0]
            if len(cand):
                k = cand[int(np.argmax(W[i, cand]))]
                best[i, pos[int(b)]] = W[i, k]
                argbest[i, pos[int(b)]] = int(k)

    rbh_rescue = P["rbh"]
    rbh_floor = P["rbh_floor"]
    sim_cutoff, sim_rel = P["sim_cutoff"], P["sim_rel"]
    policy = getattr(cfg, "MATCH_POLICY", "threshold")
    if policy not in {"threshold", "all_crossbatch", "unique_rbh"}:
        raise ValueError("Unknown MATCH_POLICY: %r" % policy)

    compat = np.zeros((n, n), dtype=bool)
    decisions = []
    for i in range(n):
        for j in range(i + 1, n):
            if bidx[i] == bidx[j]:
                continue
            w = W[i, j]
            bj, bi_ = pos[int(bidx[j])], pos[int(bidx[i])]

            finite = bool(np.isfinite(w))
            standard = (finite and w >= sim_cutoff
                        and w >= sim_rel * best[i, bj]
                        and w >= sim_rel * best[j, bi_])

            rbh = (finite and rbh_rescue
                   and argbest[i, bj] == j and argbest[j, bi_] == i
                   and w >= rbh_floor)

            accepted = bool(standard or rbh)
            reason = "standard_and_rbh" if standard and rbh else "standard" if standard else "rbh_rescue" if rbh else "rejected"
            if policy == "all_crossbatch":
                accepted = finite
                reason = "all_crossbatch_control" if accepted else "nonfinite"
            elif policy == "unique_rbh":
                ci = np.where(bidx == bidx[j])[0]
                cj = np.where(bidx == bidx[i])[0]
                unique_i = int(np.count_nonzero(W[i, ci] == best[i, bj])) == 1
                unique_j = int(np.count_nonzero(W[j, cj] == best[j, bi_])) == 1
                accepted = bool(finite and w >= sim_cutoff and unique_i and unique_j
                                and argbest[i, bj] == j and argbest[j, bi_] == i)
                reason = "unique_reciprocal_argmax" if accepted else "rejected"
            if accepted:
                compat[i, j] = compat[j, i] = True
            if return_decisions:
                decisions.append({
                    "node_i": int(i), "node_j": int(j),
                    "batch_i": int(bidx[i]), "batch_j": int(bidx[j]),
                    "similarity": float(w), "finite": finite,
                    "accepted": accepted, "reason": reason,
                    "standard": bool(standard), "rbh_rescue": bool(rbh),
                    "best_i_to_batch_j": float(best[i, bj]),
                    "best_j_to_batch_i": float(best[j, bi_]),
                    "argbest_i_to_batch_j": int(argbest[i, bj]),
                    "argbest_j_to_batch_i": int(argbest[j, bi_]),
                    "absolute_margin": float(w - sim_cutoff),
                    "relative_margin_i": float(w - sim_rel * best[i, bj]),
                    "relative_margin_j": float(w - sim_rel * best[j, bi_]),
                })
    return (compat, decisions) if return_decisions else compat


def connected_components(compat):
    n = compat.shape[0]
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x

    for i in range(n):
        for j in range(i + 1, n):
            if compat[i, j]:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
    root, group = {}, np.zeros(n, dtype=int)
    for i in range(n):
        r = find(i)
        if r not in root:
            root[r] = len(root)
        group[i] = root[r]
    return group, len(root)


def build_anchor_groups(batch_infos, cfg, return_decisions=False):
    nodes, prof, mk, bidx, ncell = build_nodes(batch_infos)
    W = similarity_matrix(prof, mk, bidx, cfg)
    result = compat_matrix(W, bidx, cfg, return_decisions=return_decisions)
    if return_decisions:
        compat, decisions = result
    else:
        compat = result
    group, n_groups = connected_components(compat)
    node_index = {nd: i for i, nd in enumerate(nodes)}
    node_group = {nd: int(group[i]) for i, nd in enumerate(nodes)}
    output = (nodes, node_index, W, compat, node_group, n_groups)
    return output + (decisions,) if return_decisions else output
