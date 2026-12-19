"""Recompute the Vallet contrasts, metatype links and scMC workflow comparison in S8.

Use the extended workbook with 57 populated S8 rows or the revised supplement.
All calculations use archived paired observations. No model is fitted here.
"""
import argparse
import csv
import json
from hashlib import sha256
from io import TextIOWrapper
from itertools import product
from math import isclose, isfinite
from pathlib import Path
from zipfile import ZipFile

from lxml import etree as ET
import numpy as np
from openpyxl import load_workbook
from scmc_s8 import BREAKS, EXTENDED_ROW, LAST_ROW, comparisons

SEEDS = (1, 18)
BOTH, MATCHED = "donor_excluded", "donor_excluded_culture_matched"
FULL, INPUT, SINGLE, POOLED = "threshold", "no_link", "one_to_one", "pooled_pca"
ARMS = {FULL: "E", INPUT: "C", SINGLE: "F", POOLED: "B"}
RULES = (
    (FULL, INPUT, "Full scMACA − input PCs (CC)"),
    (SINGLE, INPUT, "One-to-one − input PCs (CC)"),
    (POOLED, INPUT, "Pooled PCA (GG) − input PCs (CC)"),
    (FULL, SINGLE, "Full scMACA − one-to-one"),
)
DRAWS, RESAMPLE_SEED = 10_000, 20261208
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
S1 = "xl/worksheets/sheet1.xml"
S8 = "xl/worksheets/sheet8.xml"
BOOK = "xl/workbook.xml"
NAME = "scMACA_Supplementary_Tables.xlsx"
BASE_ROWS = (57, 86, LAST_ROW, EXTENDED_ROW)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def close(a, b):
    return isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-10)


def records(path):
    if path.suffix.lower() == ".csv":
        with path.open(encoding="utf-8-sig", newline="") as f:
            yield from csv.DictReader(f)
        return
    wb = load_workbook(path, data_only=True, read_only=True)
    try:
        rows = wb["D matching induction"].values
        header = next(rows)
        for row in rows:
            yield dict(zip(header, row, strict=True))
    finally:
        wb.close()


def donor_records(path):
    if path.suffix.lower() != ".zip":
        yield from records(path)
        return
    # In the optional study archive, D denotes stimulated and N unstimulated.
    # Read the two members directly without extracting any other archive data.
    with ZipFile(path) as archive:
        for seed in SEEDS:
            name = f"figure5/matching/score/seed{seed}/donors.csv"
            require(archive.namelist().count(name) == 1, f"Missing or duplicate member {name}")
            with archive.open(name) as raw, TextIOWrapper(raw, encoding="utf-8-sig", newline="") as f:
                for row in csv.DictReader(f):
                    require(int(row["seed"]) == seed, f"Wrong seed in {name}")
                    yield dict(row, matching_arm=row["arm"], cells_D=row["n_stim"], cells_N=row["n_control"])


def read_errors(path):
    errors, observed = {}, {}
    for row in donor_records(path):
        donor = int(row["donor"])
        key = (int(row["seed"]), row["pool"], row["matching_arm"], donor)
        require(key not in errors, f"Duplicate donor, seed, pool and arm at {key}")
        d, n = int(row["cells_D"]), int(row["cells_N"])
        measured = float(row["measured_induction"])
        bias = float(row["predicted_induction"]) - measured
        require(min(d, n) > 0 and isfinite(bias), f"Invalid measurement at {key}")
        if path.suffix.lower() != ".zip":
            require(close(row["signed_bias"], bias), f"Signed bias disagrees with prediction at {key}")
        require(close(row["absolute_error"], abs(bias)), f"Induction error disagrees with prediction at {key}")
        prior = observed.setdefault(donor, (d, n, measured))
        require(prior[:2] == (d, n) and close(prior[2], measured), f"Inconsistent query donor {donor}")
        errors[key] = abs(bias)
    donors = sorted(observed)
    require(len(donors) == 10 and 40 in donors, "Expected the ten Vallet donors including donor 40")
    require(sum(d + n for d, n, _ in observed.values()) == 9737, "Vallet cell count differs")
    require(set(errors) == set(product(SEEDS, (BOTH, MATCHED), ARMS, donors)),
            "Expected a complete paired design across all donors, seeds, pools and arms")
    return donors, {(s, p, m): np.array([errors[s, p, m, d] for d in donors])
                    for s, p, m in product(SEEDS, (BOTH, MATCHED), ARMS)}


def read_links(path):
    by_key = {}
    for r in records(path):
        key = (r["cohort"].lower(), int(r["seed"]))
        require(key not in by_key, f"Repeated graph {key}")
        a, b, c = (int(r[m]) for m in ("M2", "M3", "M4"))
        require(0 <= a <= b <= c and b - a == int(r["extra_edges"]), f"Inconsistent links at {key}")
        by_key[key] = [key[0].title(), f"Seed {key[1]}", a, b, c, b - a]
    order = list(product(("lawlor", "vallet"), SEEDS))
    require(set(order) == set(by_key), "Expected both cohorts and both seeds")
    return [by_key[k] for k in order]


def calculate(source, graph, original):
    donors, e = read_errors(source)
    links = read_links(graph)
    draws = np.random.default_rng(RESAMPLE_SEED).integers(0, len(donors), (DRAWS, len(donors)))

    def summary(v):
        lo, hi = np.percentile(v[draws].mean(axis=1), [2.5, 97.5])
        return [float(v.mean()), float(lo), float(hi)]

    # Reconcile each arm and each original full-versus-comparator contrast.
    for i, (pool, seed) in enumerate(product((BOTH, MATCHED), SEEDS)):
        for method, col in ARMS.items():
            cell = f"{col}{12 + i}"
            require(close(e[seed, pool, method].mean(), original[cell]), f"Check S8!{cell}")
        for j, baseline in enumerate((INPUT, SINGLE)):
            delta = e[seed, pool, FULL] - e[seed, pool, baseline]
            for col, val in zip("CDEF", summary(delta) + [int((delta < 0).sum())], strict=True):
                cell = f"{col}{21 + 2*i + j}"
                require(close(val, original[cell]), f"Check S8!{cell}")

    contrasts, sensitivity, positive = [], [], []
    for first, second, label in RULES:
        for seed in SEEDS:
            both = e[seed, BOTH, first] - e[seed, BOTH, second]
            matched = e[seed, MATCHED, first] - e[seed, MATCHED, second]
            change = matched - both
            higher = {d for d, value in zip(donors, change) if value > 0}
            contrasts.append([f"Seed {seed}", label, *summary(change), len(higher)])
            if (first, second) == (FULL, INPUT):
                positive.append(higher)
                for term, vector in [("Matched", matched), ("Matched − Both", change)]:
                    loo = np.array([np.delete(vector, i).mean() for i in range(len(donors))])
                    sensitivity.append([f"Seed {seed}", term, float(vector.mean()), float(loo.min()),
                                        float(loo.max()), float(loo[donors.index(40)])])
    return contrasts, sensitivity, links, len(set.intersection(*positive))


def text_cell(sheet, address, value):
    cell = sheet.find(f".//{NS}c[@r='{address}']")
    node = cell.find(f"{NS}is/{NS}t") if cell.get("t") == "inlineStr" else cell.find(NS+"v")
    require(cell.get("t") in ("inlineStr", "str") and node is not None, f"Unexpected string at {address}")
    node.text = value


def extend(sheet, contrasts, sensitivity, links, common, direct, preserve=False):
    data, merges = sheet.find(NS+"sheetData"), sheet.find(NS+"mergeCells")
    original = {int(r.get("r")): r for r in data}
    require(max(original) in BASE_ROWS, "Expected extended or revised Table S8")
    # A complete earlier edition already has the first five pages. Check its
    # cached numbers against the recalculations, retaining their exact precision.
    keep = LAST_ROW if preserve else 57
    for idx, row in original.items():
        if idx > keep:
            data.remove(row)
    for merge in list(merges):
        if int(merge.get("ref").split(":")[0][1:]) > keep:
            merges.remove(merge)

    def styles(row):
        return [cell.get("s") for cell in original[row]]

    def add(idx, values=(), kind="space", formulas=None):
        if idx <= keep:
            return
        height = {"space": 8, "title": 24, "note": 31, "head": 32}.get(kind, 18)
        if idx in (100, 110, 153, 158):
            height = 45
        row = ET.SubElement(data, NS+"row", r=str(idx), ht=str(height), customHeight="1")
        if not values:
            return
        if kind in ("title", "note"):
            ET.SubElement(merges, NS+"mergeCell", ref=f"A{idx}:F{idx}")
            fmt = styles(30 if kind == "title" else 31)
        elif kind == "head":
            fmt = styles(35)
        else:
            fmt = styles(46 + idx % 2)
            if kind in ("means", "metric", "culture"):
                decimal = styles(36 + idx % 2)[2]
                if kind == "culture":
                    fmt[5] = fmt[2]
                    fmt[1:5] = [decimal] * 4
                elif kind == "means":
                    fmt[2:] = [decimal] * 4
                else:
                    fmt[2:5] = [decimal] * 3
            if kind == "loo":
                fmt[5] = fmt[2]
            if kind == "count":
                fmt[2:] = [fmt[5]] * 4
            if kind == "stability":
                fmt[2:5] = [fmt[5]] * 3
                fmt[5] = styles(36 + idx % 2)[2]
        for col, val, style in zip("ABCDEF"[:len(values)], values, fmt, strict=True):
            string = isinstance(val, str)
            cell = ET.SubElement(row, NS+"c", r=col+str(idx), s=style, t="str" if string else "n")
            if formulas and col in formulas:
                ET.SubElement(cell, NS+"f").text = formulas[col]
            ET.SubElement(cell, NS+"v").text = str(val)

    add(58)
    add(59, ["How restricting the reference culture changes CD25 induction error in Vallet"], "title")
    add(60, ["For each donor, we calculated the difference in absolute error between methods under each reference rule. "
             "A positive change (Matched minus Both) means that restricting the reference culture increased the first method’s error relative to the second."], "note")
    add(61, [f"This post hoc analysis used 10,000 paired resamples of ten donors (seed {RESAMPLE_SEED}). "
             "Limits are the 2.5th and 97.5th percentiles of the mean change. Predictions and references stayed fixed. "
             "Both fits used the same donors."], "note")
    add(62, ["Fit seed", "Difference in absolute error", "Mean change", "Lower 95% limit",
             "Upper 95% limit", "Donors with positive change (of 10)"], "head")
    for k, values in enumerate(contrasts):
        seed_idx = k % 2
        first, second, _ = RULES[k // 2]
        a, b = ARMS[first], ARMS[second]
        matched, both = 14 + seed_idx, 12 + seed_idx
        formula = f"({a}{matched}-{b}{matched})-({a}{both}-{b}{both})"
        if first == FULL:
            top = 21 + 2*seed_idx + int(second == SINGLE)
            formula = f"C{top + 4}-C{top}"
        add(63+k, values, "value", {"C": formula})
    add(71)
    add(72, ["Sensitivity to individual donors in Vallet, full scMACA minus input PCs (CC)"], "title")
    add(73, [f"For full scMACA versus input PCs, {common} of 10 donors showed a positive change at both seeds. "
             "We omitted each donor in turn from the mean without refitting. The range covers all ten omissions. "
             "Donor 40 is shown separately as the example in Fig. 5c."], "note")
    add(74, ["Fit seed", "Reference comparison", "All ten donors", "Lowest nine-donor mean",
             "Highest nine-donor mean", "Mean without donor 40"], "head")
    for k, values in enumerate(sensitivity):
        add(75+k, values, "loo", {"C": f"C{[25,63,27,64][k]}"})
    add(79)
    add(80, ["Metatype links in the retrospective CD45RA and CCR7 comparison"], "title")
    add(81, ["Each link connects two metatypes in different batches and is counted once. "
             "M3 retains the metatypes matched by M2 for each batch pair. Adding links can also change the "
             "representative cells, alignment anchors and local corrections."], "note")
    add(82, ["Study", "Fit seed", "M2, one-to-one", "M3, same metatypes with extra links",
             "M4, full scMACA", "Additional links (M3 − M2)"], "head")
    for i, values in enumerate(links, 83):
        add(i, values, "count", {"F": f"D{i}-C{i}"})
    for i, (kind, values, formulas) in direct.items():
        add(i, values, kind, formulas)
    merges.set("count", str(len(merges)))
    last = max(direct, default=86)
    sheet.find(NS+"dimension").set("ref", f"A1:F{last}")
    if last == EXTENDED_ROW:
        # A4 export from Excel can split the last column off an A3 sheet.
        # Retain the six manual page groups, including the repeated title.
        sheet.find(NS+"pageSetup").attrib.update(
            {"paperSize": "9", "orientation": "landscape", "scale": "67"})
    breaks = sheet.find(NS+"rowBreaks")
    for row in (57, *BREAKS, LAST_ROW):
        if row < last and not any(b.get("id") == str(row) for b in breaks):
            ET.SubElement(breaks, NS+"brk", id=str(row), min="0", max="16383", man="1")
    for attr in ("count", "manualBreakCount"):
        breaks.set(attr, str(len(breaks)))


def describe_endpoints(sheet, part, full):
    """Keep query, reference and error definitions aligned across all supported layouts."""
    if part == S1:
        text_cell(sheet, "C8", "RNA and surface proteins (CD25, CD45RA and CCR7)")
        text_cell(sheet, "C10", "RNA and surface proteins (CD25, CD69, CD45RA and CCR7)")
        if full:
            text_cell(sheet, "F8", "Fig. 5, Table 1, Suppl. Fig. 4a,b and Table S8")
            text_cell(sheet, "F10", "Table 1, Table S8 and Suppl. Figs. 4c–e, 5")
        for idx, height in ((8, 55), (10, 66)):
            sheet.find(f".//{NS}row[@r='{idx}']").set("ht", str(height))
    elif part == S8:
        text_cell(sheet, "A3", "We transformed antibody count x as ln[1 + x / exp(mean(ln(1 + counts)))] within each cell’s panel. "
                  "CD25 and CD69 errors use study-specific normalised protein units. CD45RA and CCR7 errors are dimensionless "
                  "after division by each marker’s SD among eligible references.")
        text_cell(sheet, "B6", "4,575 naive or memory CD4 and CD8 T cells from 10 donors after 24 h of anti-CD3/CD28. "
                  "Each of 95 donor–run groups had ≥5 such T cells per culture.")
        text_cell(sheet, "A31", "Queries and references were unstimulated T cells from different donors (10 per study). "
                  "Lawlor used the T-cell subtypes and eligible donor–run groups in row 6, with medium alone and different "
                  "runs for queries and references. Vallet used DMSO alone.")
        sheet.find(f".//{NS}row[@r='31']").set("ht", "35")


def update(base, dest, results, direct, preserve=False):
    # Preserve the native print layout, formula caches, hyperlinks and untouched worksheets.
    with ZipFile(base) as src, ZipFile(dest, "w") as out:
        for entry in src.infolist():
            raw = src.read(entry)
            if entry.filename in (BOOK, S1, S8):
                xml = ET.fromstring(raw)
                if entry.filename == S1:
                    if not preserve:
                        text_cell(xml, "E8", "Ten donors each provided unstimulated T cells and T cells stimulated for 48 h with anti-CD3/CD28.")
                        text_cell(xml, "E12", "Two processing batches from one vaccine study each included four different donors. We compared day 7 with pre-boost day 0 within donors.")
                        xml.find(f".//{NS}row[@r='12']").set("ht", "42")
                elif entry.filename == S8 and not preserve:
                    text_cell(xml, "B5", "9,737 CD3-selected T cells from ten donors. Both cultures received DMSO. One received anti-CD3/CD28 for 48 h. We excluded azithromycin-treated cells.")
                    text_cell(xml, "D5", "Absolute error in each donor’s mean CD25 difference (stimulated minus unstimulated). The two cultures contain different cells. Donors have equal weight.")
                    xml.find(f".//{NS}row[@r='5']").set("ht", "79")
                    extend(xml, *results, direct)
                elif entry.filename == S8:
                    extend(xml, *results, direct, preserve=True)
                else:
                    area = xml.find(f".//{NS}definedName[@name='_xlnm.Print_Area'][@localSheetId='7']")
                    area.text = f"'S8'!$A$1:$F${max(direct, default=86)}"
                describe_endpoints(xml, entry.filename, bool(direct))
                raw = ET.tostring(xml, encoding="UTF-8", xml_declaration=True, standalone=True)
            out.writestr(entry, raw)


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True, help="Extended or revised supplementary workbook")
    parser.add_argument("--induction", type=Path, required=True,
                        help="Figure 5 source workbook, induction CSV or scMACA_table_inputs.zip")
    parser.add_argument("--graphs", type=Path, required=True, help="Graph summary from paper/revision/run.py")
    parser.add_argument("--scmc", type=Path, help="Donor summaries from paper/scmc_direct/score.py")
    parser.add_argument("--stability", type=Path,
                        help="Fixed-candidate summary.csv for the additional S8 page (requires --scmc)")
    parser.add_argument("--out", type=Path, required=True, help="Fresh directory for final workbook and checks")
    args = parser.parse_args()
    if args.stability is not None and args.scmc is None:
        parser.error("--stability requires --scmc")
    args.out.mkdir(exist_ok=True, parents=True)
    target = args.out / NAME
    if target.exists() or target.resolve() == args.base.resolve():
        raise FileExistsError("Select an output directory without an existing supplementary workbook.")
    wb = load_workbook(args.base, read_only=True, data_only=True)
    try:
        require(wb.sheetnames == [f"S{i}" for i in range(1, 9)], "Expected S1 to S8")
        sheet = wb["S8"]
        require(sheet.max_row in BASE_ROWS and sheet["A57"].value == "Vallet", "Wrong base workbook")
        require(sheet.max_row < LAST_ROW or args.scmc, "Pass --scmc to retain the direct comparison.")
        require(sheet.max_row < EXTENDED_ROW or args.stability, "Pass --stability to retain the additional page.")
        preserve = sheet.max_row >= LAST_ROW and args.stability is not None
        original = {c.coordinate: c.value for r in sheet.rows for c in r if c.value is not None}
    finally:
        wb.close()
    results = calculate(args.induction, args.graphs, original)
    direct, provenance = comparisons(args.scmc, original, args.stability, results[2]) if args.scmc else ({}, {})
    update(args.base, target, results, direct, preserve=preserve)
    with ZipFile(target) as z:
        require(z.testzip() is None, "Invalid XLSX archive")
    wb = load_workbook(target, read_only=True, data_only=True)
    try:
        cells = {c.coordinate: c.value for r in wb["S8"].rows for c in r if c.value is not None}
        require(wb["S8"].max_row == max(direct, default=86), "Incorrect S8 print extent")
        for start, rows in zip((63, 75, 83), results[:3], strict=True):
            for i, row in enumerate(rows, start):
                for letter, val in zip("ABCDEF", row, strict=True):
                    saved = cells[f"{letter}{i}"]
                    require(saved == val if isinstance(val, str) else close(saved, val), f"Check {letter}{i}")
    finally:
        wb.close()
    for i, (_, row, _) in direct.items():
        for letter, val in zip("ABCDEF", row):
            saved = cells[f"{letter}{i}"]
            require(saved == val if isinstance(val, str) else close(saved, val), f"Check {letter}{i}")
    audit = dict(input_sha256={key: sha256(getattr(args, key).read_bytes()).hexdigest()
                                for key in ("base", "induction", "graphs")},
                 bootstrap_seed=RESAMPLE_SEED, draws=DRAWS, numpy=np.__version__,
                 positive_at_both_seeds=results[3], donors=10)
    if direct:
        audit["scmc"] = provenance
    (args.out / "s8_checks.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(f"Verified paired results, donor sensitivity and link counts in {target.name}.")


if __name__ == "__main__":
    run()

