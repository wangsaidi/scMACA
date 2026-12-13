"""Pair saved scMC fits with the original five controls on the same retained cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "revision"))
from run import ARMS, CONDITIONS, MARKERS, SEEDS, replay, sha

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from threadpoolctl import threadpool_limits

POOLS = ["donor_excluded", "donor_excluded_culture_matched"]
CD25 = {"M4": "threshold", "M2": "one_to_one", "M0": "no_link",
        "M1": "pooled_pca", "scMC": "scMC"}


def retrieve(z, y, groups, condition):
    """Transfer the mean protein signal. Include every tie at the 30th neighbour."""
    pred = np.full_like(y, np.nan)
    concordance = np.full(len(y), np.nan)
    for q, refs in groups:
        assert len(refs) >= 30
        reference = z[refs]
        for start in range(0, len(q), 96):
            rows = q[start:start + 96]
            dist = cdist(z[rows], reference, metric="euclidean")
            cutoff = np.partition(dist, 29, axis=1)[:, 29] + 64*np.finfo(float).eps*dist.max(1)
            ix, col = np.nonzero(dist <= cutoff[:, None])
            counts = np.bincount(ix, minlength=len(rows))
            assert counts.min() >= 30
            offsets = np.r_[0, counts.cumsum()[:-1]]
            selected = refs[col]
            pred[rows] = np.add.reduceat(y[selected], offsets, axis=0) / counts[:, None]
            same = condition[rows[ix]] == condition[selected]
            concordance[rows] = np.add.reduceat(same.astype(int), offsets) / counts
    assert np.isfinite(pred).all() and np.isfinite(concordance).all()
    return pred, concordance


def evaluate(m, coords, cohort, seed, signals=None):
    """Calculate cell errors, then weight runs equally within donors."""
    condition = m.condition.to_numpy(str)
    donor = m.donor.to_numpy(str)
    run = m.run.to_numpy(str)
    y = m[MARKERS].to_numpy(float)
    assert np.isfinite(y).all()
    scale = np.zeros_like(y)
    matched, mixed = [], []
    for (d, r, c), q in m.groupby(["donor", "run", "condition"]).indices.items():
        refs = np.flatnonzero((donor != d) & (run != r) & (condition == c))
        assert len(refs) >= 30
        scale[q] = y[refs].std(0, ddof=0)
        matched.append((q, refs))
        if signals is not None:
            # A Vallet capture belongs to a single donor and condition.
            other = np.flatnonzero(donor != d)
            np.testing.assert_array_equal(refs, other[condition[other] == c])
            mixed.append((q, other))
    assert np.all(scale > 0)
    runs, changes, diagnostic = [], [], []
    for arm, z in coords.items():
        values = np.column_stack([y, signals]) if signals is not None and arm in CD25 else y
        pred, frac = retrieve(z, values, matched, condition)
        assert np.all(frac == 1)
        error = np.abs(pred[:, :2] - y) / scale
        table = m[["donor", "run", "condition"]].assign(
            cohort=cohort, seed=seed, arm=arm, CD45RA=error[:, 0], CCR7=error[:, 1])
        runs.append(table)
        if values.shape[1] == 2:
            continue
        mix, same = retrieve(z, values[:, 2:], mixed, condition)
        for person in sorted(set(donor)):
            stim, ctrl = [(donor == person) & (condition == c) for c in ("D", "N")]
            assert stim.any() and ctrl.any()
            observed = signals[stim].mean() - signals[ctrl].mean()
            for pool, inferred in zip(POOLS, (mix[:, 0], pred[:, 2])):
                change = inferred[stim].mean() - inferred[ctrl].mean()
                changes.append(dict(seed=seed, pool=pool, donor=person, arm=CD25[arm],
                    n_stim=stim.sum(), n_control=ctrl.sum(), measured_induction=observed,
                    predicted_induction=change, absolute_error=abs(change-observed)))
            if arm in ("M4", "M1", "scMC"):
                for label, take in zip(("D", "N"), (stim, ctrl)):
                    diagnostic.append(dict(seed=seed, method={"M4":"scMACA", "M1":"pooled_PCA", "scMC":"scMC"}[arm],
                        donor=person, condition=label, n=take.sum(),
                        mixed_same_condition_fraction=same[take].mean(),
                        measured=signals[take].mean(), mixed=mix[take].mean(), matched=pred[take, 2].mean()))
    keys = ["cohort", "seed", "condition", "donor", "arm"]
    tab = pd.concat(runs).groupby(keys + ["run"], as_index=False).agg(
        cells=("CD45RA", "size"), CD45RA=("CD45RA", "mean"), CCR7=("CCR7", "mean"))
    donors = tab.groupby(keys, as_index=False).agg(
        cells=("cells", "sum"), runs=("run", "size"), CD45RA=("CD45RA", "mean"), CCR7=("CCR7", "mean"))
    donors["Joint"] = (donors.CD45RA + donors.CCR7) / 2
    return donors, changes, diagnostic


def load_and_score(args, cohort, seed):
    local = Path(cohort) / f"seed{seed}"
    fit = args.inputs / local
    comparator = args.fits / local / "embedding.npz"
    with threadpool_limits(limits=1):
        _, ids, coords = replay(fit, cohort, seed)
        assert list(coords) == ARMS and pd.Index(ids).is_unique
        with np.load(comparator, allow_pickle=False) as ar:
            foreign = pd.Index(ar["fit_id"].astype(str))
            z = ar["Z"]
            assert foreign.is_unique and set(foreign) == set(ids)
            assert z.shape == (len(ids), 40) and z.dtype == np.float64
            assert np.linalg.matrix_rank(z) == 40
            batches = ar["batch"].astype(str)[foreign.get_indexer(ids)]
            info = json.loads((fit/"diagnostics.json").read_bytes())
            np.testing.assert_array_equal(batches, [str(x["batch"]) for x in info["cell_assignments"]])
            coords["scMC"] = z[foreign.get_indexer(ids)]
        m = pd.read_csv(fit / "proteins.csv", float_precision="round_trip",
                        dtype={k: str for k in ["cell_id", "run", "condition", "donor"]})
        assert m.cell_id.is_unique and m.donor.nunique() == 10 and m.notna().all().all()
        assert m.groupby("condition").size().to_dict() == (
            dict(Baseline=3643, CD3_CD28=4575, LPS=3913) if cohort == "lawlor" else dict(N=4980, D=4757))
        ix = pd.Index(ids).get_indexer(m.cell_id)
        assert ix.min() >= 0
        assert all(np.isfinite(a).all() for a in coords.values())
        aligned = {k: np.ascontiguousarray(a[ix], dtype=float) for k, a in coords.items()}
        signal = None
        if cohort == "vallet":
            cd = pd.read_csv(args.cd25, dtype={"fit_id": str}, float_precision="round_trip")
            assert cd.fit_id.is_unique and set(cd.fit_id) == set(ids)
            signal = cd.set_index("fit_id").loc[m.cell_id, "CD25"].to_numpy(float)
            assert np.isfinite(signal).all() and np.all(signal >= 0)
        return evaluate(m, aligned, cohort, seed, signal), m, sha(comparator)


def paired(table, field, control, random_seed):
    """The two seeds are repeated fits on the same ten individuals."""
    tables = [table[table.seed == k].pivot(index="donor", columns="arm", values=field).sort_index()
              for k in SEEDS]
    assert tables[0].index.equals(tables[1].index) and len(tables[0]) == 10
    draws = np.random.default_rng(random_seed).integers(0, 10, size=(10000, 10))
    for k, estimates in zip([*SEEDS, "Mean"], [*tables, (tables[0]+tables[1])/2]):
        assert np.isfinite(estimates.to_numpy()).all()
        diff = (estimates[control] - estimates.scMC).to_numpy()
        lo, hi = np.percentile(diff[draws].mean(axis=1), [2.5, 97.5])
        omitted = (diff.sum() - diff) / 9
        yield dict(seed=k, donors=len(diff), full=estimates[control].mean(), scMC=estimates.scMC.mean(),
                   delta=diff.mean(), ci_low=lo, ci_high=hi, wins=(diff < -1e-12).sum(),
                   ties=(np.abs(diff) <= 1e-12).sum(), losses=(diff > 1e-12).sum(),
                   loo_min=omitted.min(), loo_max=omitted.max())


def summarize(joint, cd):
    records = []
    for (study, condition), table in joint.groupby(["cohort", "condition"]):
        for metric in ["Joint", *MARKERS]:
            for row in paired(table, metric, "M4", 20261212):
                records.append(dict(cohort=study, condition=condition, metric=metric, **row))
    for pool, table in cd.groupby("pool"):
        for row in paired(table, "absolute_error", "threshold", 20261208):
            records.append(dict(cohort="vallet", condition=pool, metric="CD25", **row))
    return pd.DataFrame(records)


def main():
    if not __debug__:
        raise RuntimeError("Keep validation assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("inputs", "fits", "cd25", "out"):
        parser.add_argument("--"+flag, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 5))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    jobs = [(ds, k) for ds in CONDITIONS for k in SEEDS]
    hashes = {"cd25": sha(args.cd25)}
    donors, changes, diagnostic = [], [], []
    metadata = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        tasks = [pool.submit(load_and_score, args, ds, k) for ds, k in jobs]
        for (ds, k), task in zip(jobs, tasks):
            (results, cd, checks), m, digest = task.result()
            if ds in metadata:
                pd.testing.assert_frame_equal(metadata[ds], m, check_exact=True)
            metadata[ds] = m
            hashes[f"{ds}_seed{k}"] = digest
            donors.append(results)
            changes.extend(cd)
            diagnostic.extend(checks)
    joint = pd.concat(donors, ignore_index=True)
    cd = pd.DataFrame(changes)
    assert len(joint) == 600 and len(cd) == 200 and len(diagnostic) == 120
    outputs = {"joint/donors.csv": joint, "cd25/donors.csv": cd,
               "diagnostics/culture_checks.csv": pd.DataFrame(diagnostic),
               "contrasts.csv": summarize(joint, cd)}
    for name, table in outputs.items():
        target = args.out / name
        target.parent.mkdir(exist_ok=True)
        table.to_csv(target, index=False, float_format="%.17g")
        hashes[name] = sha(target)
    (args.out/"hashes.json").write_text(json.dumps(hashes, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
