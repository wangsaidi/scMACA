"""Replay the one-to-one comparison on the same cells, PCs and metatype scores."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .anchor import anchor_align
from .cli import decode, write_json
from .matching import connected_components
from .matching_control import compat_matrix


def replay(fit, output, keep_batch_order):
    cfg = SimpleNamespace(**decode(json.loads((fit / "effective_config.json").read_bytes())))
    diagnostics = json.loads((fit / "diagnostics.json").read_bytes())
    if diagnostics["matching_policy"] != "threshold":
        raise ValueError("The starting fit must use the multiple-partner threshold policy.")
    with np.load(fit / "alignment_components.npz", allow_pickle=False) as arrays:
        shared = arrays["shared_pca"]
        cell_ids = arrays["cell_ids"].astype(str)
    assignments = diagnostics["cell_assignments"]
    np.testing.assert_array_equal(cell_ids, [str(r["cell_id"]) for r in assignments])
    cell_batch = np.array([diagnostics["batch_name_to_index"][r["batch"]] for r in assignments])
    cell_node = np.array([r["node"] for r in assignments], dtype=int)
    confident = np.array([r["anchor_confident"] for r in assignments], dtype=bool)
    nodes = sorted(diagnostics["nodes"], key=lambda r: r["node"])
    np.testing.assert_array_equal([r["node"] for r in nodes], np.arange(len(nodes)))
    node_batch = np.array([r["batch_index"] for r in nodes])
    np.testing.assert_array_equal(node_batch[cell_node], cell_batch)
    weights = np.full((len(nodes), len(nodes)), -np.inf)
    recorded = np.zeros(weights.shape, dtype=bool)
    for pair in diagnostics["candidate_pairs"]:
        i, j = pair["node_i"], pair["node_j"]
        weights[i, j] = weights[j, i] = decode(pair["similarity"])
        recorded[i, j] = recorded[j, i] = pair["accepted"]
    cfg.MATCH_POLICY = "threshold"
    np.testing.assert_array_equal(compat_matrix(weights, node_batch, cfg), recorded)
    if keep_batch_order:
        cfg.BATCH_ORDER_OVERRIDE = diagnostics["alignment"]["order"]
    cfg.MATCH_POLICY = "threshold_one_to_one"
    selected = compat_matrix(weights, node_batch, cfg)
    groups, _ = connected_components(selected)
    result, alignment = anchor_align(
        shared, cell_batch, cell_node, selected, groups, confident,
        len(np.unique(cell_batch)), cfg, verbose=False, return_diagnostics=True
    )
    if not np.isfinite(result).all():
        raise ValueError("The alignment produced nonfinite coordinates.")
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Use an empty output directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp)
        columns = pd.read_csv(fit / "embedding.csv", nrows=0).columns[1:]
        pd.DataFrame(result, index=cell_ids, columns=columns).to_csv(stage / "embedding.csv", index_label="cell")
        i, j = np.where(np.triu(recorded, 1))
        pd.DataFrame({"node_i": i, "node_j": j, "similarity": weights[i, j],
                      "selected_one_to_one": selected[i, j]}).to_csv(stage / "threshold_edges.csv", index=False)
        write_json(stage / "comparison.json", {
            "seed": cfg.SEED, "cells": len(cell_ids), "threshold_links": len(i),
            "one_to_one_links": int(np.count_nonzero(np.triu(selected, 1))),
            "keep_batch_order": keep_batch_order, "batch_order": alignment["order"],
        })
        output.mkdir(exist_ok=True)
        for path in stage.iterdir():
            path.replace(output / path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fit", type=Path, required=True, help="Completed scMACA threshold-fit directory")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--keep-batch-order", action="store_true", help="Use the order of the original threshold fit")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        replay(args.fit, args.out, args.keep_batch_order)


if __name__ == "__main__":
    main()
