"""Recompute the paired scMC comparison for Supplementary Table S8.

No cells or fitted coordinates are distributed with this module. It consumes
the three donor-level exports from paper/scmc_direct/score.py. The optional
last page also uses the graph summaries and the fixed-candidate stability audit.
"""
from __future__ import annotations

import csv
from hashlib import sha256
from math import isclose, isfinite

import numpy as np

LAST_ROW = 144
EXTENDED_ROW = 174
BREAKS = (86, 116)
SEEDS = ("1", "18")
JOINT = {"lawlor": ("Baseline", 3643, 36), "vallet": ("N", 4980, 39)}
STIMULATED = (
    ("lawlor", "CD3_CD28", "Anti-CD3/CD28", 4575),
    ("lawlor", "LPS", "LPS", 3913),
    ("vallet", "D", "Anti-CD3/CD28, 48 h", 4757),
)
CULTURES = {"Both": "donor_excluded", "Matched": "donor_excluded_culture_matched"}
ARMS = ("M0", "M1", "M2", "M3", "M4", "scMC")
CD25 = {"no_link": "C", "pooled_pca": "B", "one_to_one": "F", "threshold": "E", "scMC": None}
METHODS = {"scMACA": "threshold", "scMC": "scMC", "pooled_PCA": "pooled_pca"}
DRAWS = 10_000


def require(test, message):
    if not test:
        raise ValueError(message)


def check(a, b, key):
    require(isclose(float(a), float(b), abs_tol=1e-11, rel_tol=1e-11), f"Inconsistent {key}")


def read(path, fields):
    records = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[k] for k in fields.split())
            require(all(key) and key not in records, f"Missing or duplicate key in {path.name}")
            records[key] = row
    return records


def resample(diff, seed):
    """Only the weights of the ten paired donors change."""
    require(diff.shape == (10,) and np.isfinite(diff).all(), "Expected ten paired donors")
    indices = np.random.default_rng(seed).integers(0, 10, size=(DRAWS, 10))
    limits = np.quantile(diff[indices].mean(axis=1), [.025, .975])
    return [float(diff.mean()), *map(float, limits), int((diff < -1e-12).sum())]


def marker_arrays(records, study, condition, cells):
    """Align both seeds and all six methods on the same ten donors."""
    keys = [k for k in records if k[:2] == (study, condition)]
    donors = sorted({k[3] for k in keys})
    label = f"{study}/{condition}"
    expected = {(study, condition, s, d, a) for s in SEEDS for d in donors for a in ARMS}
    require(len(donors) == 10 and set(keys) == expected, f"Incomplete {label} marker records")
    arrays = {(m, a): np.empty((2, 10)) for m in ("Joint", "CD45RA", "CCR7") for a in ARMS}
    for i, seed in enumerate(SEEDS):
        for idx, donor in enumerate(donors):
            ref = records[study, condition, "1", donor, "M4"]
            for arm in ARMS:
                r = records[study, condition, seed, donor, arm]
                for field in ("cells", "runs"):
                    require(int(r[field]) == int(ref[field]) > 0, f"Different {field} in {label}")
                for m in ("Joint", "CD45RA", "CCR7"):
                    value = float(r[m])
                    require(isfinite(value) and value >= 0, f"Invalid marker error in {label}")
                    arrays[m, arm][i, idx] = value
                check((float(r["CD45RA"]) + float(r["CCR7"])) / 2, r["Joint"], "joint error")
        check(sum(int(records[study, condition, seed, d, "M4"]["cells"]) for d in donors), cells, label)
    return donors, arrays


def stability_counts(path, links, base):
    """Check both the graph export and any M4 link counts already in S8."""
    records = read(path, "cohort seed")
    order = [(study, seed) for study in JOINT for seed in SEEDS]
    require(set(records) == set(order) and len(links) == len(order), "Expected four stability records")
    results = []
    for i, (key, graph) in enumerate(zip(order, links, strict=True), 83):
        r = records[key]
        for field, expected in (("tau", 0.30), ("rho", 0.60), ("delta", 0.06)):
            check(r[field], expected, f"{field} for {key}")
        total, accepted, kept, rejected, excluded, uncertain = (
            int(r[f]) for f in ("candidates", "accepted", "certified_accepted", "rejected",
                                "certified_rejected", "uncertified"))
        require(0 <= kept <= accepted and accepted > 0 and 0 <= excluded <= rejected
                and total == accepted + rejected == kept + excluded + uncertain,
                f"Inconsistent stability counts for {key}")
        require(graph[:2] == [key[0].title(), f"Seed {key[1]}"] and accepted == graph[4],
                f"Stability and M4 graph counts disagree for {key}")
        if f"E{i}" in base:
            check(accepted, base[f"E{i}"], f"M4 link count in S8!E{i}")
        results.append([*graph[:2], total, accepted, kept, 100 * kept / accepted])
    return results


def comparisons(root, base, stability=None, links=None):
    paths = [root / f for f in ("joint/donors.csv", "cd25/donors.csv", "diagnostics/culture_checks.csv")]
    j = read(paths[0], "cohort condition seed donor arm")
    c = read(paths[1], "pool seed donor arm")
    h = read(paths[2], "seed method donor condition")
    selected, participants = {}, {}
    for study, (condition, n, first) in JOINT.items():
        participants[study], arrays = marker_arrays(j, study, condition, n)
        for i in range(len(SEEDS)):
            check(base[f"F{first+i}"], n, study)
            for col, arm in zip("CDE", ARMS[2:5], strict=True):
                check(arrays["Joint", arm][i].mean(), base[f"{col}{first+i}"], study)
        selected[study] = arrays
    donors = sorted({k[2] for k in c})
    require(len(donors) == 10 and len(c) == 200 and len(h) == 120, "Incomplete CD25 inputs")
    induction = {}
    for p, (label, pool) in enumerate(CULTURES.items()):
        for arm, col in CD25.items():
            errors = np.empty((2, 10))
            for i, seed in enumerate(SEEDS):
                totals = [0, 0]
                for idx, donor in enumerate(donors):
                    r = c[pool, seed, donor, arm]
                    ref = c[CULTURES["Both"], "1", donor, "threshold"]
                    for pos, field in enumerate(("n_stim", "n_control")):
                        require(int(r[field]) == int(ref[field]) > 0, "CD25 cell counts differ")
                        totals[pos] += int(r[field])
                    check(r["measured_induction"], ref["measured_induction"], "CD25 measurement")
                    err = abs(float(r["predicted_induction"]) - float(r["measured_induction"]))
                    check(err, r["absolute_error"], "CD25 error")
                    errors[i, idx] = err
                require(totals == [4757, 4980], "Wrong CD25 populations")
                if col:
                    check(errors[i].mean(), base[f"{col}{12 + 2*p + i}"], arm)
            induction[label, arm] = errors
    diagnostic = {}
    for name, arm in METHODS.items():
        values = []
        for seed in SEEDS:
            for donor in donors:
                d, n = (h[seed, name, donor, v] for v in ("D", "N"))
                ref = c[CULTURES["Both"], seed, donor, arm]
                require(int(d["n"]) == int(ref["n_stim"]) and int(n["n"]) == int(ref["n_control"]),
                        "CD25 diagnostic cell counts differ")
                fractions = [float(r["mixed_same_condition_fraction"]) for r in (d, n)]
                require(all(0 <= f <= 1 for f in fractions), "Invalid neighbour fraction")
                changes = [float(d[k]) - float(n[k]) for k in ("measured", "mixed", "matched")]
                check(changes[0], ref["measured_induction"], "observed change")
                for change, pool in zip(changes[1:], CULTURES.values(), strict=True):
                    check(change, c[pool, seed, donor, arm]["predicted_induction"], "predicted change")
                values.append([100 * np.mean(fractions), *changes])
        diagnostic[name] = np.mean(values, axis=0).tolist()
    audit = {"inputs": {f.relative_to(root).as_posix(): sha256(f.read_bytes()).hexdigest() for f in paths},
             "donors_per_study": 10, "seeds": [1, 18], "draws": DRAWS,
             "marker_bootstrap_seed": 20261212, "cd25_bootstrap_seed": 20261208}
    extra, counts = [], []
    if stability is not None:
        require(links is not None, "Stability checks require the M4 graph counts")
        counts = stability_counts(stability, links, base)
        audit["inputs"]["stability/summary.csv"] = sha256(stability.read_bytes()).hexdigest()
        audit["stimulated_cells"] = {}
        for study, condition, label, n in STIMULATED:
            paired, arrays = marker_arrays(j, study, condition, n)
            require(paired == participants[study], f"Donors differ in {study}/{condition}")
            extra.append((study.title(), label, n, arrays))
            audit["stimulated_cells"][f"{study}/{condition}"] = n
    return make_rows(selected, induction, diagnostic, extra, counts), audit


def make_rows(selected, induction, diagnostic, extra=(), counts=()):
    rows = {}

    def add(i, kind="space", values=(), formulas=None):
        if isinstance(values, str):
            values = [values]
        require(i not in rows, f"Duplicate row {i}")
        rows[i] = (kind, list(values), formulas or {})

    def averages(i):
        return {c: f"AVERAGE({c}{i-2}:{c}{i-1})" for c in "CDEF"}

    add(87)
    add(88, "title", "Direct comparison with scMC in unstimulated T cells")
    add(89, "note", "Both workflows used RNA from the same 16,382 Lawlor and 9,737 Vallet cells. Each used its own preprocessing. Full scMACA used 50 dimensions and scMC used 40. This comparison cannot isolate the effect of adding matching partners.")
    add(90, "note", "The joint error averages the standardised CD45RA and CCR7 errors for 3,643 Lawlor and 4,980 Vallet T cells. Rows 31–41 give the reference rules, scaling and matching controls. Lower errors indicate closer agreement with measured protein levels.")
    add(91, "head", ["Study", "Fit seed", "Input PCs (M0)", "Pooled PCA (M1)", "Full scMACA (M4)", "scMC"])
    add(98)
    add(99, "title", "Mean standardised errors and percentage reduction relative to scMC")
    add(100, "head", ["Study", "Endpoint", "Full scMACA", "scMC", "Reduction relative to scMC (%)", "Donors with lower error at both seeds (of 10)"])
    add(107)
    add(108, "title", "Paired differences in standardised error, full scMACA minus scMC")
    add(109, "note", "Negative differences favour full scMACA. We averaged errors across seeds within each donor and resampled the ten paired donors 10,000 times (seed 20261212). The 2.5th and 97.5th percentiles describe sensitivity to donor weighting at fixed predictions.")
    add(110, "head", ["Study", "Endpoint", "Mean difference", "Lower 95% limit", "Upper 95% limit", "Donors with lower mean error (of 10)"])
    for j, (study, arrays) in enumerate(selected.items()):
        for i, seed in enumerate(("Seed 1", "Seed 18", "Mean across seeds")):
            r = 92 + j*3 + i
            vals = [arrays["Joint", a] for a in ("M0", "M1", "M4", "scMC")]
            results = [float((x if i == 2 else x[i]).mean()) for x in vals]
            add(r, "means", [study.title(), seed, *results], averages(r) if i == 2 else {"E": f"E{r-56}"})
        for i, m in enumerate(("Joint", "CD45RA", "CCR7")):
            r = 101 + j*3 + i
            a, b = arrays[m, "M4"], arrays[m, "scMC"]
            require(b.mean() > 0, "Relative reduction is undefined")
            pct = 100 * (1 - float(a.mean()) / float(b.mean()))
            win = int(((a - b < -1e-12).all(axis=0)).sum())
            formulas = {"E": f'IFERROR(100*(1-C{r}/D{r}),"n.a.")'}
            if i == 0:
                formulas.update(C=f"E{r-7}", D=f"F{r-7}")
            label = [study.title(), m]
            add(r, "metric", [*label, float(a.mean()), float(b.mean()), pct, win], formulas)
            add(r+10, "value", [*label, *resample((a-b).mean(axis=0), 20261212)], {"C": f"C{r}-D{r}"})
    add(117)
    add(118, "title", "Mean absolute error in Vallet CD25 induction under two reference rules")
    add(119, "note", "We predicted the change in normalised CD25 for each donor using 9,737 T cells. References came from both cultures (Both) or only the query culture (Matched) in other donors. Rows 9–15 give the input and centroid controls.")
    add(120, "head", ["References", "Fit seed", "Pooled PCA", "One-to-one matching", "Full scMACA", "scMC"])
    add(127)
    add(128, "title", "Paired differences in absolute CD25 induction error, full scMACA minus scMC")
    add(129, "note", "Negative differences favour full scMACA. Limits are the 2.5th and 97.5th percentiles of 10,000 paired donor resamples (seed 20261208), with predictions held fixed. The mean across seeds uses the same ten donors, each counted once.")
    add(130, "head", ["References", "Fit seed", "Mean difference", "Lower 95% limit", "Upper 95% limit", "Donors with lower error (of 10)"])
    for j, label in enumerate(CULTURES):
        for i, seed in enumerate(("Seed 1", "Seed 18", "Mean across seeds")):
            r = 121 + 3*j + i
            series = [induction[label, arm] for arm in ("pooled_pca", "one_to_one", "threshold", "scMC")]
            part = [x.mean(axis=0) if i == 2 else x[i] for x in series]
            formulas = averages(r) if i == 2 else dict(zip("CDE", (f"{c}{12+2*j+i}" for c in "BFE")))
            add(r, "means", [label, seed, *[float(x.mean()) for x in part]], formulas)
            add(r+10, "value", [label, seed, *resample(part[2]-part[3], 20261208)], {"C": f"E{r}-F{r}"})
    add(137)
    add(138, "title", "Exploratory analysis of neighbour composition and mean CD25 induction in Vallet")
    add(139, "note", "With both cultures eligible, we averaged each cell’s percentage of same-culture neighbours, weighting cultures within donors, donors and seeds equally. Fig. 5c reports the fraction of cells with only same-culture neighbours at seed 1.")
    add(140, "note", "Induction is the stimulated mean minus the unstimulated mean in normalised CD25 units. Bias is predicted minus measured induction. Opposite errors can cancel when averaged across donors.")
    add(141, "head", ["Method", "Same-culture neighbours, Both (%)", "Measured induction", "Predicted induction, Both", "Predicted induction, Matched", "Mean bias, Both"])
    for r, (name, vals) in enumerate(diagnostic.items(), 142):
        formulas = {"F": f"D{r}-C{r}"}
        if r > 142:
            formulas["C"] = "$C$142"
        add(r, "culture", ["Pooled PCA" if name == "pooled_PCA" else name, *vals, vals[2]-vals[1]], formulas)
    require(set(rows) == set(range(87, LAST_ROW+1)), "Missing row in the scMC section")
    if extra:
        additional_page(add, extra, counts)
        require(set(rows) == set(range(87, EXTENDED_ROW+1)), "Missing row in the additional comparisons")
    return dict(sorted(rows.items()))


def additional_page(add, extra, counts):
    """Summarise the other cultures and the link bound without refitting."""
    add(145)
    add(146, "title", "Exploratory comparison of CD45RA and CCR7 prediction in three stimulated cultures")
    add(147, "note", "References were T cells from other donors in the same culture condition. In Lawlor, "
        "queries and references met the T-cell criteria in row 6 and came from different sequencing runs. "
        "LPS denotes lipopolysaccharide.")
    add(148, "note", "The joint error averages the two standardised absolute errors (row 32). We averaged "
        "seeds 1 and 18 within donors, then weighted the ten donors equally. Rows 33–34 describe M2–M4. "
        "Reductions compare full scMACA (M4) with scMC.")
    add(149, "head", ["Study", "Culture (query cells)", "Input PCs (M0)", "Pooled PCA (M1)",
                      "One-to-one (M2)", "Extra links (M3)"])
    add(153, "head", ["Study", "Culture", "Full scMACA (M4)", "scMC", "Reduction relative to scMC (%)",
                      "Donors with lower M4 error at both seeds (of 10)"])
    add(157, "note", "Negative paired differences in joint error favour M4 over scMC. The 95% limits are the "
        "2.5th and 97.5th percentiles of the mean difference across 10,000 paired resamples of ten donors "
        "(seed 20261212). Predictions stayed fixed.")
    add(158, "head", ["Study", "Culture", "Mean M4 − scMC", "Lower 95% limit", "Upper 95% limit",
                      "Donors with lower mean M4 error (of 10)"])
    add(162, "head", ["Study", "Culture", "CD45RA, M4", "CD45RA, scMC", "CCR7, M4", "CCR7, scMC"])
    for i, (study, culture, n, arrays) in enumerate(extra):
        label = [study, culture]
        add(150+i, "means", [study, f"{culture} ({n:,})",
                             *(float(arrays["Joint", a].mean()) for a in ARMS[:4])])
        a, b = arrays["Joint", "M4"], arrays["Joint", "scMC"]
        require(b.mean() > 0, "Relative reduction is undefined")
        pct = 100 * (1 - float(a.mean()) / float(b.mean()))
        win = int((a - b < -1e-12).all(axis=0).sum())
        joint, marker = 154 + i, 163 + i
        add(joint, "metric", [*label, float(a.mean()), float(b.mean()), pct, win],
            {"C": f"AVERAGE(C{marker},E{marker})", "D": f"AVERAGE(D{marker},F{marker})",
             "E": f'IF(D{joint}=0,"n.a.",100*(1-C{joint}/D{joint}))'})
        add(159+i, "value", [*label, *resample((a-b).mean(axis=0), 20261212)],
            {"C": f"C{joint}-D{joint}"})
        add(marker, "means", [*label, *(float(arrays[m, arm].mean())
                                        for m in ("CD45RA", "CCR7") for arm in ("M4", "scMC"))])
    add(166)
    add(167, "title", "Stability of accepted metatype links under bounded changes in similarity (Eq. 4a)")
    add(168, "note", "We held the candidate pairs and thresholds (τ = 0.30, ρ = 0.60) fixed. Each finite "
        "similarity score could change by at most δ = 0.06 in either direction. Row and column maxima "
        "could change. We counted each cross-batch pair once.")
    add(169, "note", "A link must remain accepted if its margin in Eq. (4a) is at least δ. Other links "
        "may also persist. The percentage is the share of accepted M4 links meeting this sufficient "
        "condition. The bound applies to matching decisions only.")
    add(170, "head", ["Study", "Fit seed", "Candidate pairs", "Accepted links (M4)",
                      "Links guaranteed to remain", "Guaranteed share (%)"])
    for i, values in enumerate(counts, 171):
        add(i, "stability", values, {"D": f"E{i-88}", "F": f"100*E{i}/D{i}"})
