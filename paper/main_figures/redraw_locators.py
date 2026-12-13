"""Regenerate the three publication input-PC insets independently from coordinates."""
import argparse
import hashlib
import re
from io import BytesIO
from pathlib import Path

from lxml import etree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pymupdf as pdf

from figure2.locator import draw as cell_lines
from figure3.locators import blood, dendritic

MM = 72 / 25.4
SVG = "{http://www.w3.org/2000/svg}"
STYLE = {"font.family": "DejaVu Sans", "font.size": 5.6, "axes.linewidth": .48,
         "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "scMACA-Fig3-immune",
         "axes.unicode_minus": True, "figure.facecolor": "white", "savefig.facecolor": "white"}

# Coordinates are in PDF points on the design canvas. The placement rectangle
# locates the approved reference inset in its retained PDF panel component.
INSETS = [
    ("Figure_2a_cell_lines", cell_lines, pdf.Rect(1.5, 13.85, 88.85, 60.82) * MM,
     "47d94b1747114b54fc3e0643aba212fd2d36e6bc8a3beafe74a7b02808226561", None),
    ("Figure_3a_blood", blood, pdf.Rect(1, 16, 167, 134),
     "0f0101227f1171779b98920edd4e49180d4301947b9e1ac8fa916e40a9b66295", pdf.Rect(1, 6.25*MM, 167, 6.25*MM+118)),
    ("Figure_3c_dendritic", dendritic, pdf.Rect(1, 31, 120, 110),
     "bd90c374dffe224afe30cbf4dbf22885f63851d4cf686ffdd44ad452cd363612", pdf.Rect(2*MM, 10.5*MM, 2*MM+119, 10.5*MM+79)),
]


def cropped_pdf(source, rect):
    dest = pdf.open()
    page = dest.new_page(width=rect.width, height=rect.height)
    page.show_pdf_page(page.rect, source, 0, clip=rect)
    return dest


def render(fn, clip, stem):
    with plt.rc_context(STYLE):
        figure = fn()
        pdf_content = BytesIO()
        svg_content = BytesIO()
        figure.savefig(pdf_content, format="pdf", metadata={"CreationDate": None, "ModDate": None})
        figure.savefig(svg_content, format="svg", metadata={"Date": None})
        plt.close(figure)
    with pdf.open(stream=pdf_content.getvalue(), filetype="pdf") as src, cropped_pdf(src, clip) as dst:
        dst.save(stem.with_suffix(".pdf"), garbage=4, deflate=True, no_new_id=True)
    root = etree.fromstring(svg_content.getvalue())
    prefix = "inset_" + fn.__name__ + "_"
    ids = {element.get("id"):prefix+element.get("id") for element in root.iter() if element.get("id")}
    for element in root.iter():
        for key, value in list(element.attrib.items()):
            if key == "id":
                element.set(key, ids[value])
            elif key.endswith("href") and value.startswith("#"):
                element.set(key, "#" + ids[value[1:]])
            elif "url(#" in value:
                element.set(key, re.sub(r"url\(#([^)]+)\)", lambda item:"url(#"+ids[item[1]]+")", value))
    root.set("width", f"{clip.width:.8f}pt")
    root.set("height", f"{clip.height:.8f}pt")
    root.set("viewBox", f"{clip.x0} {clip.y0} {clip.width} {clip.height}")
    root.set("overflow", "hidden")
    etree.ElementTree(root).write(str(stem.with_suffix(".svg")), encoding="utf-8", xml_declaration=True)


def draw_inset(index, directory):
    label, func, clip, _, _ = INSETS[index]
    stem = directory / label
    render(func, clip, stem)
    return stem


def include_svg(root, path, destination):
    node = etree.parse(str(path)).getroot()
    node.set("x", str(destination.x0))
    node.set("y", str(destination.y0))
    node.set("width", str(destination.width))
    node.set("height", str(destination.height))
    root.append(node)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for index, (label, _, _, expected, _) in enumerate(INSETS):
        stem = draw_inset(index, args.out)
        with pdf.open(stem.with_suffix(".pdf")) as doc:
            pixels = doc[0].get_pixmap(dpi=144, alpha=False)
            digest = hashlib.sha256(pixels.samples).hexdigest()
        status = "exact" if digest == expected else "different rendering"
        print(f"{label}: {status} at 144 dpi (SHA-256 {digest})")


if __name__ == "__main__":
    main()

