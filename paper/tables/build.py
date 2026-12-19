"""Build Supplementary Tables S1–S8 and optionally the five figure Source Data workbooks."""

import argparse
import subprocess
import sys
from collections import defaultdict
from contextlib import contextmanager
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
from statistics import mean
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from openpyxl import Workbook
from table_style import sheet
from endpoints import add_endpoints, save_tables


HERE = Path(__file__).resolve().parent
DATA = HERE / "inputs"


def read_rows(filename):
    with (DATA / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def genotype_concordance():
    frequencies = read_rows("genotype_vote_counts.csv")
    links = {(int(r["seed"]), r["matching_rule"]): int(r["links"])
             for r in read_rows("accepted_matching_links.csv")}
    result = []
    for seed in (1, 18):
        for arm in ("Shared input PCs", "One-to-one", "Multiple partners"):
            subset = [r for r in frequencies if int(r["seed"]) == seed and r["matching_rule"] == arm]
            queries = sum(int(r["queries"]) for r in subset)
            concordant = sum(int(r["queries"]) * int(r["correct_among_15"]) for r in subset)
            assert queries == 3234 and all(0 <= int(r["correct_among_15"]) <= 15 for r in subset)
            result.append((seed, arm, links.get((seed, arm), "N/A"), queries, 15 * queries, concordant))
    return result


def donor_errors():
    blocks = read_rows("kotliar_run_errors.csv")
    donors = sorted({r["donor"] for r in blocks})
    result = []
    for pool, label in [("Other donors", "Other donors"),
                        ("Other donors and other run", "Other donors, different sequencing run")]:
        for donor in donors:
            sizes, errors = [], []
            for seed in (1, 18):
                for method in ("Centroid scMACA", "Full scMACA"):
                    subset = [r for r in blocks if r["reference_pool"] == pool and r["donor"] == donor
                              and int(r["seed"]) == seed and r["method"] == method]
                    assert subset and len({r["run"] for r in subset}) == len(subset)
                    sizes.append(sum(int(r["query_cells"]) for r in subset))
                    errors.append(mean(float(r["mean_error"]) for r in subset))
            assert len(set(sizes)) == 1
            result.append((label, donor, sizes[0], *errors))
    assert sum(r[2] for r in result[:5]) == 12743
    return result


def simulation_composition():
    by_state = defaultdict(list)
    for record in read_rows("simulation_state_counts.csv"):
        batch_counts = [int(record[f"batch{b}"]) for b in range(3)]
        by_state[record["scenario"], record["state"]].append((*batch_counts, sum(batch_counts)))
    def interval(values):
        low, high = min(values), max(values)
        return low if low == high else f"{low}–{high}"
    result = []
    for (scenario, state), counts in by_state.items():
        assert len(counts) == 10
        result.append((scenario, state, *[interval(vals) for vals in zip(*counts)]))
    return result


def supplementary(output, stability=None):
    specs = json.loads((DATA / "supplementary_design.json").read_text(encoding="utf-8"))
    computed = {"S2": genotype_concordance(), "S3": donor_errors(), "S5": simulation_composition()}
    book = Workbook()
    book.remove(book.active)
    book.properties.creator = book.properties.lastModifiedBy = "scMACA authors"
    book.properties.title = "scMACA supplementary tables"
    for key, spec in specs.items():
        sheet(book, key, spec["notes"], spec["headers"], computed.get(key, spec.get("rows")),
              spec["widths"], {int(k): v for k, v in spec["formats"].items()}, spec["title"])
        add_endpoints(book[key], spec)
    from revision.apply_revision import apply
    target = output / "scMACA_Supplementary_Tables.xlsx"
    with TemporaryDirectory(dir=output) as tmp:
        base = Path(tmp) / target.name
        save_tables(book, base)
        extended = Path(tmp) / "extended.xlsx"
        apply(base, extended)
        # Recompute the post hoc S8 block from the matching local source records.
        # The worked example and the core library never enter this path.
        root = HERE.parents[1]
        graphs = HERE.parent / "revision/inputs/partner_effect_20261212/report/graphs.csv"
        induction = root / "release_assets/scMACA_table_inputs.zip"
        if stability is None:
            default = root / "release_assets/stability/summary.csv"
            if default.is_file():
                stability = default
        checked = Path(tmp) / "checked"
        subprocess.run([sys.executable, "-B", str(HERE / "update_s8.py"),
                        "--base", str(extended), "--graphs", str(graphs),
                        "--induction", str(induction), "--scmc", str(root / "release_assets/scmc_direct"),
                        *(["--stability", str(stability)] if stability is not None else []),
                        "--out", str(checked)], check=True)
        shutil.copyfile(checked / target.name, target)
        shutil.copyfile(checked / "s8_checks.json", output / "s8_checks.json")


def verify_input(path, entry):
    digest = sha256()
    with path.open("rb") as data:
        for block in iter(lambda: data.read(1 << 20), b""):
            digest.update(block)
    if path.stat().st_size != entry["bytes"] or digest.hexdigest() != entry["sha256"]:
        raise ValueError(f"Input failed verification: {entry['file']}")


@contextmanager
def input_root(source, manifest, selected):
    required = [entry for entry in manifest if entry["file"].split("/")[0] in selected]
    if source.is_dir():
        for entry in required:
            verify_input(source / entry["file"], entry)
        yield source
        return
    with TemporaryDirectory() as folder, ZipFile(source) as archive:
        root = Path(folder)
        if len(archive.namelist()) != len(set(archive.namelist())):
            raise ValueError("The input bundle has duplicate member names.")
        for entry in required:
            # Only materialise pinned members. Reject a wrong length before extracting.
            member = archive.getinfo(entry["file"])
            if member.file_size != entry["bytes"]:
                raise ValueError(f"Unexpected size: {entry['file']}")
            local = root / entry["file"]
            local.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(member) as inp, local.open("wb") as out:
                shutil.copyfileobj(inp, out)
            verify_input(local, entry)
        yield root


def build_figures(source, figures, output):
    manifest = json.loads((DATA / "source_manifest.json").read_text(encoding="utf-8"))
    with input_root(source, manifest, {f"figure{i}" for i in figures}) as root:
        # Isolate the input root per subprocess, including repeated calls from notebooks.
        import subprocess
        import sys
        env = {**os.environ, "SCMACA_TABLE_INPUTS": str(root.resolve()), "PYTHONDONTWRITEBYTECODE": "1"}
        (output / "source").mkdir(exist_ok=True)
        for number in figures:
            subprocess.run([sys.executable, str(HERE / "source_data/run.py"),
                            str(number), str(output)], env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="Destination for Excel workbooks and cell companions")
    parser.add_argument("--source-inputs", type=Path, help="Verified scMACA_table_inputs.zip or its extracted folder")
    parser.add_argument("--stability", type=Path,
                        help="S8 link audit CSV (default: release_assets/stability/summary.csv if present)")
    parser.add_argument("--figures", nargs="+", type=int, choices=range(2, 7),
                        help="Subset of Source Data workbooks to rebuild (default with inputs: 2 through 6)")
    args = parser.parse_args()
    if args.figures and not args.source_inputs:
        parser.error("--figures requires --source-inputs")
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest) as temp:
        stage = Path(temp)
        supplementary(stage, args.stability)
        if args.source_inputs:
            build_figures(args.source_inputs.resolve(), sorted(set(args.figures or range(2, 7))), stage)
        for file in sorted(stage.rglob("*")):
            if file.is_file():
                final = dest / file.relative_to(stage)
                final.parent.mkdir(parents=True, exist_ok=True)
                file.replace(final)
    print("Supplementary Tables S1–S8 written.")


if __name__ == "__main__":
    main()
