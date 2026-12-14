"""Reproduce the approved layout of Figures 2–6 and Supplementary Figures 1–7."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np
import PIL
import pymupdf as fitz

from layout import ASSETS, make
from vector import vectors


HERE = Path(__file__).resolve().parent
REFERENCE = json.loads((HERE / "reference.json").read_text(encoding="utf-8"))


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check(value, expected, name):
    if value != expected:
        raise ValueError(f"Mismatch for {name}. Check the assets and pinned versions.")


def check_pdf(path):
    with fitz.open(path) as document:
        rendered = [
            sha(page.get_pixmap(dpi=REFERENCE["render_dpi"], alpha=False).samples)
            for page in document
        ]
    check(rendered, REFERENCE["render_sha256"][path.name], path.name)
    return rendered


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True, help="Dedicated output directory")
    out = cli.parse_args().out.resolve()
    if not __debug__:
        cli.error("Use Python without -O so layout checks are enabled.")
    if out.is_relative_to(ASSETS) or out.is_relative_to(HERE):
        cli.error("Select a destination outside the input assets and scripts.")
    for name, expected in REFERENCE["source_sha256"].items():
        path = ASSETS / name
        if not path.is_file():
            cli.error(f"Missing release_assets/final_layout/{name}. See README.md.")
        check(sha(path.read_bytes()), expected, name)

    plates = out / "main_figures"
    supplement = out / "supplementary_figures" / "scMACA_Supplementary_Figures.pdf"
    meta = out / "metadata"
    for directory in (plates, supplement.parent, meta):
        directory.mkdir(parents=True, exist_ok=True)
    report = {
        "versions": {
            "Python": platform.python_version(),
            "PyMuPDF": fitz.__version__,
            "Pillow": PIL.__version__,
            "numpy": np.__version__,
        },
        "source_sha256": REFERENCE["source_sha256"],
        "png_sha256": {},
        "render_dpi": REFERENCE["render_dpi"],
        "render_sha256": {},
    }
    for index in range(2, 7):
        make(index, plates, meta)
        vectors(index, plates, meta)
        image = plates / f"Figure_{index}.png"
        pdf = image.with_suffix(".pdf")
        digest = sha(image.read_bytes())
        check(digest, REFERENCE["png_sha256"][image.name], image.name)
        report["png_sha256"][image.name] = digest
        report["render_sha256"][pdf.name] = check_pdf(pdf)

    subprocess.run([
        sys.executable, "-B", str(HERE / "layout_supplement.py"),
        str(ASSETS / "Supplementary_Figures.pdf"), str(supplement),
        "--qa", str(meta / "supplement"),
    ], check=True)
    report["supplement_sha256"] = sha(supplement.read_bytes())
    check(report["supplement_sha256"], REFERENCE["supplement_sha256"], supplement.name)
    report["render_sha256"][supplement.name] = check_pdf(supplement)
    (meta / "layout_verification.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print("Verified 5 PNGs, 12 rendered PDF pages and the complete supplement.")


if __name__ == "__main__":
    main()
