"""Verify the five original paper Source Data workbooks and extract their worksheets as typed rows."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from openpyxl import load_workbook


def extract(source, output):
    expected = json.loads((Path(__file__).parent / "inputs/paper_workbooks.json").read_text(encoding="utf-8"))
    output.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output) as scratch:
        stage = Path(scratch)
        for name, digest in expected.items():
            src = source / name
            if not src.is_file():
                raise FileNotFoundError(f"Supply the original paper attachment {name}.")
            if hashlib.sha256(src.read_bytes()).hexdigest() != digest:
                raise ValueError(f"{name} differs from the paper version listed in paper_workbooks.json.")
            book = load_workbook(src, read_only=True, data_only=True)
            try:
                dest = stage / name.replace(".xlsx", "_rows.zip")
                with ZipFile(dest, "w") as archive:
                    inventory = []
                    for idx, sheet in enumerate(book, 1):
                        member = f"{idx:02d}.jsonl.gz"
                        n = 0
                        with archive.open(member, "w") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
                            for row in sheet.values:
                                gz.write((json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8"))
                                n += 1
                        inventory.append({"worksheet": sheet.title, "file": member, "rows_including_headers": n})
                    archive.writestr("worksheets.json", json.dumps(inventory, indent=2, ensure_ascii=False))
                print(f"Verified and extracted {name} ({len(inventory)} worksheets).", flush=True)
            finally:
                book.close()
        for file in stage.glob("*_rows.zip"):
            file.replace(output / file.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, required=True, help="Directory containing Figures 2–6 Source Data attachments")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    extract(args.paper, args.out)
