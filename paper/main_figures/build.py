"""Redraw the five results figures from their publication source data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from lxml import etree
import pymupdf as pdf

HERE = Path(__file__).resolve().parent
MM = 72 / 25.4


def finish_dimensions(stem):
    """Convert the 183-mm design grid into the 180-mm publication plate."""
    path = stem.with_suffix(".pdf")
    with pdf.open(path) as source, pdf.open() as book:
        art = source[0]
        assert abs(art.rect.width - 183 * MM) < 0.03
        height = art.rect.height * 180 / 183
        page = book.new_page(width=180 * MM, height=height)
        page.show_pdf_page(page.rect, source, 0)
        book.set_metadata(source.metadata)
        data = book.tobytes(garbage=4, deflate=True, no_new_id=True)
    path.write_bytes(data)
    svg = stem.with_suffix(".svg")
    tree = etree.parse(str(svg))
    tree.getroot().set("width", "180mm")
    tree.getroot().set("height", f"{height/MM:.8f}mm")
    tree.write(str(svg), encoding="utf-8", xml_declaration=True)


def draw(number, out):
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        source = HERE / f"figure{number}"
        sys.path.insert(0, str(source))
        stem = stage / f"Figure_{number}_art"
        if number == 2:
            import plate
            plate.draw(stage, stage)
        elif number in (3, 4):
            import data_figure
            from blood_marrow_layout import build
            data_figure.draw(stage)
            build(number, stage / f"Figure_{number}.pdf", stage)
        else:
            from immune_layout import render
            render(number, stage)
        if number != 2:
            finish_dimensions(stem)
        with pdf.open(stem.with_suffix(".pdf")) as doc:
            page = doc[0]
            assert len(doc) == 1 and abs(page.rect.width/MM - 180) < 0.02
            assert page.rect.height < 170.02 * MM and not page.get_images(full=True)
        for ext in (".pdf", ".svg"):
            path = stem.with_suffix(ext)
            path.replace(out / path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Output directory")
    parser.add_argument("--figure", type=int, choices=range(2, 7), help="Draw one main result figure")
    parser.add_argument("--jobs", type=int, default=2, help="Maximum concurrent figure processes")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.figure:
        draw(args.figure, args.out.resolve())
        return
    def render_one(number):
        subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--figure",
                        str(number), "--out", str(args.out.resolve())], check=True)
    with ThreadPoolExecutor(max_workers=min(args.jobs, 5)) as executor:
        list(executor.map(render_one, range(2, 7)))


if __name__ == "__main__":
    main()
