"""Fit the approved Vallet and Human Immune panels to a double-column print page."""
from datetime import datetime, timezone
from io import BytesIO
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.text import Text
import pymupdf as pdf

HERE = Path(__file__).resolve().parent
WIDTH_MM = 183
MM = 72 / 25.4
GAP_MM = 0.5
HEIGHTS = {5: (40, 36, 46, 46), 6: (50, 45, 73)}

DATE = datetime(2026, 12, 8, tzinfo=timezone.utc)
SVG = "http://www.w3.org/2000/svg"


def restyle(fig, number, letter, height):
    fig.set_size_inches(WIDTH_MM / 25.4, height / 25.4)
    for text in fig.findobj(Text):
        text.set_fontfamily(["Arial", "DejaVu Sans"])
        text.set_fontsize(max(5.4, min(7, text.get_fontsize())))
    for label in fig.texts:
        if label.get_text() == letter:
            label.set_fontsize(8 * WIDTH_MM / 180)
            label.set_fontweight("bold")
    for axis in fig.axes:
        for layer in axis.collections:
            layer.set_rasterized(False)
    if (number, letter) == (5, "b"):
        # Both axes measure the same quantity. Keep the recovery diagonal at
        # 45 degrees even after fitting the artwork to the print page.
        for axis in fig.axes:
            axis.set_aspect("equal", adjustable="box")
    if (number, letter) == (5, "d"):
        for axis in fig.axes:
            axis.grid(False)
    if (number, letter) == (6, "a"):
        for axis in fig.axes[1:4]:
            axis.set_aspect("equal", adjustable="box")
        for label in fig.texts:
            if label.get_text() == "Input PC1":
                x,y = label.get_position()
                label.set_position((x,y-0.85/height))
    if (number, letter) == (6, "c"):
        for axis in fig.axes[2::3]:
            axis.set_aspect("equal", adjustable="box")


def render(number, out):
    source = HERE / f"figure{number}"
    sys.path.insert(0, str(source))
    from svg_group import svg_group
    if number == 5:
        from panels_ab import draw_a, draw_b
        from panel_c import draw_c
        from panel_d import draw_d
        draws = (draw_a, draw_b, draw_c, draw_d)
    else:
        from panel_a import draw_a
        from panel_b import draw_b
        from panel_c import draw_c
        draws = (draw_a, draw_b, draw_c)

    heights = HEIGHTS[number]
    width = WIDTH_MM * MM
    height = (sum(heights) + GAP_MM * (len(heights)-1)) * MM
    assert height <= 170 * MM
    title = {5: 'Figure 5. Recovery of T-cell CD25 induction after scMACA alignment depends on the reference cultures', 6: 'Figure 6. Archived scMACA neighbours change on rescoring and Harmony mixing contrasts differ across fits'}[number]
    svg = ET.Element(f"{{{SVG}}}svg", {"width": f"{WIDTH_MM}mm",
                     "height": f"{height/MM:.6f}mm", "viewBox": f"0 0 {width:.7f} {height:.7f}"})
    ET.SubElement(svg, f"{{{SVG}}}title").text = title
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"Figure_{number}_art"
    with pdf.open() as book:
        page = book.new_page(width=width, height=height)
        top = 0
        for letter, draw, h in zip("abcd", draws, heights):
            fig = draw()
            restyle(fig, number, letter, h)
            vector, scalable = BytesIO(), BytesIO()
            fig.savefig(vector, format="pdf", metadata={"CreationDate": DATE, "ModDate": DATE})
            fig.savefig(scalable, format="svg", metadata={"Date": DATE.date().isoformat()})
            plt.close(fig)
            with pdf.open(stream=vector.getvalue(), filetype="pdf") as part:
                page.show_pdf_page(pdf.Rect(0, top, width, top + h*MM), part, 0)
            svg.append(svg_group(scalable.getvalue(), letter, top))
            top += (h + GAP_MM) * MM
        book.set_metadata({"title": title})
        book.save(stem.with_suffix(".pdf"), garbage=4, deflate=True, no_new_id=True)
    ET.ElementTree(svg).write(stem.with_suffix(".svg"), encoding="utf-8", xml_declaration=True)
