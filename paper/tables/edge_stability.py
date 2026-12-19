"""Audit Eq. (4a) on all fixed cross-batch scores in the two S8 studies.

Use --inputs with the output of paper/revision/stage.py or supply the two
native fit roots used by that adapter. The M4 column in --graphs comes from
paper/revision/run.py. Only summary.csv is needed for the aggregate table.
With --details, keep candidates.csv private. To replay without cell records,
use --candidates candidates.csv --graphs graphs.csv --out fresh_dir.
Each row is one undirected candidate. The perturbation limit applies to every
score independently. Uncertified decisions may still be stable.

Run boundary checks with python -B -m doctest paper/tables/edge_stability.py.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path


def classify(score, row_max, col_max, tau, rho, delta):
    """The two endpoints of the uncertified interval are asymmetric.

    >>> classify(0.625, 0.625, 0.625, 0.5, 0.0, 0.125)
    (True, True)
    >>> classify(0.375, 0.375, 0.375, 0.5, 0.0, 0.125)
    (False, False)
    >>> classify(0.5, 1.0, 1.0, 0.25, 0.5, 0.0)
    (True, True)
    >>> classify(0.625, 1.0, 0.625, 0.25, 0.5, 0.1)
    (True, False)
    >>> classify(0.25, 0.25, 1.0, 0.25, 0.5, 0.1)
    (False, True)
    """
    gamma = min(score - tau, (score - rho * row_max) / (1 + rho),
                (score - rho * col_max) / (1 + rho))
    return gamma >= 0, gamma >= delta or gamma < -delta


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def write_csv(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fit_rows(args, cohort, seed):
    if args.inputs:
        path = args.inputs / cohort / f"seed{seed}" / "diagnostics.json"
        hashes = json.loads(path.with_name("hashes.json").read_bytes())
        config = json.loads(path.with_name("effective_config.json").read_bytes())
        recorded_seed = config["SEED"]
    elif cohort == "lawlor":
        path = args.lawlor_fits / f"scmaca_original_full__seed{seed}/native_worker_output/diagnostics.json"
        record = json.loads(path.with_name("manifest.json").read_bytes())
        hashes, recorded_seed = record["outputs_sha256"], record["overrides"]["SEED"]
    else:
        path = args.vallet_fits / f"seed{seed}/NATIVE_DIAGNOSTICS.json"
        record = json.loads(path.with_name("CHECK.json").read_bytes())
        hashes, recorded_seed = record["files"], record["seed"]
    raw = path.read_bytes()
    if recorded_seed != seed or hashlib.sha256(raw).hexdigest() != hashes[path.name]:
        raise ValueError(f"Seed or diagnostic checksum mismatch in {path}")
    fit = json.loads(raw)
    if path.name == "NATIVE_DIAGNOSTICS.json":
        fit = fit["full"]
    params = fit["matching_parameters"]
    if (fit["matching_policy"] != "threshold" or params["rbh"] or params["use_max"]
            or params["method"] != "pearson" or params["centering"] != "global"
            or params["gene_frac"] != 1):
        raise ValueError(f"Expected standard threshold matching in {path}")
    batches = {n["node"]: n["batch_index"] for n in fit["nodes"]}
    links = {(p["node_i"], p["node_j"]): p["similarity"] for p in fit["compatibility_edges"]}
    if (len(links) != len(fit["compatibility_edges"]) or len(links) != fit["n_compat_edges"]
            or set(batches) != set(range(fit["n_nodes"]))):
        raise ValueError(f"Inconsistent saved nodes or links in {path}")
    for pair in fit["candidate_pairs"]:
        i, j = pair["node_i"], pair["node_j"]
        if (not pair["finite"] or pair["accepted"] != ((i, j) in links)
                or pair["similarity"] != links.get((i, j), pair["similarity"])
                or (pair["batch_i"], pair["batch_j"]) != (batches[i], batches[j])):
            raise ValueError(f"Inconsistent candidate {(i, j)} in {path}")
        yield dict(cohort=cohort, seed=seed, tau=params["sim_cutoff"], rho=params["sim_rel"],
                   n_nodes=len(batches), node_i=i, node_j=j, batch_i=batches[i], batch_j=batches[j],
                   similarity=pair["similarity"], accepted=int(pair["accepted"]))


def summarize(cohort, seed, rows, expected, delta):
    """Reconstruct maxima per opposite batch and verify the full saved graph."""
    settings = {(float(r["tau"]), float(r["rho"]), int(r["n_nodes"])) for r in rows}
    if len(settings) != 1:
        raise ValueError("Missing candidates or inconsistent settings")
    tau, rho, n = settings.pop()
    if not all(map(math.isfinite, (tau, rho, delta))) or rho < 0 or delta < 0:
        raise ValueError("Invalid threshold or perturbation bound")
    batches, edges = {}, {}
    best = defaultdict(lambda: -math.inf)
    for row in rows:
        i, j, a, b = (int(row[k]) for k in ("node_i", "node_j", "batch_i", "batch_j"))
        s, saved = float(row["similarity"]), int(row["accepted"])
        if (i >= j or a == b or (i, j) in edges or not math.isfinite(s) or saved not in (0, 1)
                or batches.setdefault(i, a) != a or batches.setdefault(j, b) != b):
            raise ValueError(f"Invalid candidate {(i, j)}")
        edges[i, j] = s, saved
        best[i, b] = max(best[i, b], s)
        best[j, a] = max(best[j, a], s)
    if set(batches) != set(range(n)) or len(edges) != sum(
            batches[i] != batches[j] for i, j in combinations(batches, 2)):
        raise ValueError("Incomplete cross-batch candidate matrix")
    accepted = kept = excluded = 0
    for (i, j), (score, saved) in edges.items():
        yes, certified = classify(score, best[i, batches[j]], best[j, batches[i]], tau, rho, delta)
        if yes != saved:
            raise ValueError(f"Threshold decision disagrees with saved link {(i, j)}")
        accepted += yes
        kept += yes and certified
        excluded += not yes and certified
    if accepted != expected:
        raise ValueError(f"M4 link count mismatch for {cohort} seed {seed}")
    return dict(cohort=cohort, seed=seed, tau=tau, rho=rho, delta=delta, candidates=len(edges),
                accepted=accepted, certified_accepted=kept, rejected=len(edges) - accepted,
                certified_rejected=excluded, uncertified=len(edges) - kept - excluded)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("inputs", "lawlor-fits", "vallet-fits", "candidates", "graphs", "out"):
        parser.add_argument("--" + flag, type=Path, required=flag in ("graphs", "out"))
    parser.add_argument("--delta", type=float, default=0.06)
    parser.add_argument("--details", action="store_true", help="Save a private replay table")
    args = parser.parse_args()
    if (bool(args.lawlor_fits) != bool(args.vallet_fits)
            or sum(map(bool, (args.inputs, args.lawlor_fits, args.candidates))) != 1):
        parser.error("Choose --inputs, --candidates, or both --lawlor-fits and --vallet-fits")
    keys = list(product(("lawlor", "vallet"), (1, 18)))
    graphs = list(read_csv(args.graphs))
    counts = {(r["cohort"], int(r["seed"])): int(r["M4"]) for r in graphs}
    if set(counts) != set(keys) or len(graphs) != len(keys):
        raise ValueError("Expected exactly one graph per study and seed")
    groups = {key: [] for key in keys}
    if args.candidates:
        for row in read_csv(args.candidates):
            fields = ("cohort", "seed", "tau", "rho", "n_nodes", "node_i", "node_j",
                      "batch_i", "batch_j", "similarity", "accepted")
            groups[row["cohort"], int(row["seed"])].append({k: row[k] for k in fields})
    else:
        for key in keys:
            groups[key] = list(fit_rows(args, *key))
    summary = [summarize(*k, groups[k], counts[k], args.delta) for k in keys]
    if len({(r["tau"], r["rho"]) for r in summary}) != 1:
        raise ValueError("Thresholds differ between fits")
    args.out.mkdir(parents=True, exist_ok=False)
    write_csv(args.out / "summary.csv", summary)
    if args.details:
        write_csv(args.out / "candidates.csv", [r for rows in groups.values() for r in rows])


if __name__ == "__main__":
    main()
