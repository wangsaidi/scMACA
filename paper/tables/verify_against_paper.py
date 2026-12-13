"""Compare all scientific worksheets, in original row/column order, against the paper workbooks."""
from argparse import ArgumentParser
from itertools import zip_longest
from math import isclose
from pathlib import Path

from openpyxl import load_workbook


# These sheets index physical input paths, hashes, or the ZIP members described by those paths.
FORMATTING_REGISTERS = {"Read me", "Contents", "Inputs", "Files", "Provenance", "Archive members"}
MISSING = object()


def agree(a, b):
    if type(a) in (float, int) and type(b) in (float, int):
        return isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)
    return type(a) is type(b) and a == b


def compare(reference, rebuilt):
    first = load_workbook(reference, read_only=True, data_only=True)
    second = load_workbook(rebuilt, read_only=True, data_only=True)
    rows = 0
    cells = 0
    tabs = 0
    try:
        if first.sheetnames != second.sheetnames:
            raise ValueError(f"Sheet names differ in {reference.name}")
        for name in first.sheetnames:
            if name in FORMATTING_REGISTERS:
                continue
            tabs += 1
            for index, (left, right) in enumerate(zip_longest(first[name].values, second[name].values,
                                                               fillvalue=MISSING), 1):
                if left is MISSING or right is MISSING:
                    raise ValueError(f"Row count differs in {reference.name}, {name}")
                for column, (a, b) in enumerate(zip_longest(left, right, fillvalue=MISSING), 1):
                    if not agree(a, b):
                        raise ValueError(f"{reference.name}, {name}, row {index}, column {column}: {a!r} != {b!r}")
                    cells += 1
                rows += 1
    finally:
        first.close()
        second.close()
    return tabs, rows, cells


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, required=True)
    parser.add_argument("--rebuilt", type=Path, required=True)
    parser.add_argument("--supplementary-only", action="store_true",
                        help="Check only the eight-sheet companion workbook.")
    options = parser.parse_args()
    names = ["scMACA_Supplementary_Tables.xlsx", *[f"Figure_{n}_Source_Data.xlsx" for n in range(2, 7)]]
    if options.supplementary_only:
        names = names[:1]
    for filename in names:
        n_tabs, n_rows, n_cells = compare(options.paper / filename, options.rebuilt / filename)
        print(f"{filename}: {n_tabs} worksheets, {n_rows:,} rows, {n_cells:,} cell values agree.", flush=True)
