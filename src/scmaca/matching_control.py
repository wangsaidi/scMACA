"""Fixed-input matching control used for the manuscript comparisons."""
import numpy as np
from scipy.optimize import linear_sum_assignment
from .matching import _resolve_match_params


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
    if policy not in {"threshold", "all_crossbatch", "unique_rbh",
                      "threshold_one_to_one"}:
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
            # threshold_one_to_one deliberately starts from the exact inherited
            # threshold/RBH graph. Cardinality is imposed below, independently
            # for each unordered batch pair.
            if accepted:
                compat[i, j] = compat[j, i] = True
            if return_decisions:
                decision = {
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
                }
                if policy == "threshold_one_to_one":
                    decision.update(
                        threshold_accepted_before_cardinality=accepted,
                        threshold_reason_before_cardinality=reason,
                        final_accepted=False,
                        cardinality_prune_reason=None,
                    )
                decisions.append(decision)

    if policy == "threshold_one_to_one":
        threshold_compat = compat.copy()
        compat.fill(False)
        selected = set()
        for left_pos, left_batch in enumerate(batches):
            left = np.where(bidx == left_batch)[0]
            for right_batch in batches[left_pos + 1:]:
                right = np.where(bidx == right_batch)[0]
                feasible = threshold_compat[np.ix_(left, right)]
                if not np.any(feasible):
                    continue

                # A square augmentation with one dummy slot per real node lets
                # every node remain unmatched at score zero. Forbidden real-real
                # pairs have a finite score strictly below every all-dummy
                # solution, so the solver can never introduce a non-candidate.
                nl, nr = len(left), len(right)
                size = nl + nr
                score = np.zeros((size, size), dtype=np.float64)
                allowed_scores = W[np.ix_(left, right)]
                finite_allowed = allowed_scores[feasible]
                scale = max(1.0, float(np.max(np.abs(finite_allowed))))
                forbidden = -(size + 1.0) * scale
                score[:nl, :nr] = forbidden
                score[:nl, :nr][feasible] = allowed_scores[feasible]
                rows, cols = linear_sum_assignment(score, maximize=True)
                for row, col in zip(rows, cols):
                    if row < nl and col < nr and feasible[row, col]:
                        i, j = int(left[row]), int(right[col])
                        # Negative or zero-score edges are never forced: matching
                        # to the zero-weight dummy is at least as good.
                        if W[i, j] > 0.0:
                            compat[i, j] = compat[j, i] = True
                            selected.add((min(i, j), max(i, j)))

        if return_decisions:
            for decision in decisions:
                edge = (decision["node_i"], decision["node_j"])
                before = bool(decision["threshold_accepted_before_cardinality"])
                final = edge in selected
                decision["accepted"] = final
                decision["final_accepted"] = final
                if final:
                    decision["reason"] = "threshold_one_to_one_selected"
                    decision["cardinality_prune_reason"] = None
                elif before:
                    decision["reason"] = "cardinality_pruned"
                    decision["cardinality_prune_reason"] = "not_in_maximum_total_similarity_one_to_one_subgraph"
                else:
                    decision["cardinality_prune_reason"] = "not_threshold_accepted"
    return (compat, decisions) if return_decisions else compat
