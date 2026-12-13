"""Prepare the approved supplementary plates for Word without embedding their legends twice."""
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory

from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor
from lxml import etree
import numpy as np
import pymupdf

from build import FAMILY, LEADING, LEGEND_SIZE, PANEL_COUNTS, PT_PER_MM, legend_parts, read_plate


DPI = 600
ART_WIDTH = 180 * PT_PER_MM
NAME = "Supplementary_figures_1-7_EN.docx"


def artwork(folder, number, legend, destination):
    stem = f"S{number:02}_EN"
    with pymupdf.open(folder / f"{stem}.pdf") as source:
        page = source[0]
        spans = [span for block in page.get_text("dict")["blocks"]
                 for line in block.get("lines", []) for span in line["spans"]]
        start = next(span["bbox"][1] for span in spans
                     if span["text"].startswith(f"Supplementary Figure {number}."))
        scale = 3
        proof = page.get_pixmap(matrix=pymupdf.Matrix(scale, scale), colorspace=pymupdf.csGRAY)
        grey = np.frombuffer(proof.samples, dtype=np.uint8).reshape(proof.height, proof.width)
        y, x = np.nonzero(grey[:int((start - 1) * scale)] < 245)
        page_left = (page.rect.width - ART_WIDTH) / 2
        # A substituted font can extend slightly beyond the nominal figure.
        ink_left, ink_right = x.min() / scale, (x.max() + 1) / scale
        left = page_left if page_left < ink_left else ink_left - 1
        right = page_left + ART_WIDTH if page_left + ART_WIDTH > ink_right else ink_right + 1
        rect = pymupdf.Rect(left, y.min() / scale - 1.5, right, (y.max() + 1) / scale + 1.5)
        assert rect.x0 < x.min() / scale and rect.x1 > (x.max() + 1) / scale
        assert rect.y1 < start - 4
        image = page.get_pixmap(dpi=DPI, clip=rect, alpha=False)
        png = destination / f"Supplementary_Figure_{number}.png"
        image.save(png)

    # The SVG master consists of a figure and a separate final run of legend
    # texts in a distinct colour. Remove only the verified legend text objects.
    svg = etree.parse(folder / f"{stem}.svg", etree.XMLParser(no_network=True))
    ns = {"s": "http://www.w3.org/2000/svg"}
    labels = [t for t in svg.xpath("//s:text", namespaces=ns)
              if "#171717" in t.get("style", "") and float(t.get("y", "0")) > rect.y1]
    assert " ".join("".join(t.itertext()) for t in labels) == " ".join(v for v, _ in legend)
    for t in labels:
        t.getparent().remove(t)
    root = svg.getroot()
    root.set("viewBox", " ".join(f"{v:.6f}" for v in [rect.x0, rect.y0, rect.width, rect.height]))
    root.set("width", "180mm")
    height = rect.height * ART_WIDTH / rect.width
    root.set("height", f"{height / PT_PER_MM:.6f}mm")
    svg.write(destination / f"Supplementary_Figure_{number}.svg", encoding="utf-8", xml_declaration=True)
    return png, height


def build_word(folder, artwork_dir=None):
    folder = Path(folder)
    doc = Document()
    doc.core_properties.title = "scMACA supplementary figures"
    doc.core_properties.author = "scMACA authors"
    doc.core_properties.comments = ""
    core = doc.core_properties._element
    for field in ("dcterms:created", "dcterms:modified"):
        stamp = core.find(qn(field))
        if stamp is not None:
            core.remove(stamp)
    section = doc.sections[0]
    section.page_width, section.page_height = Mm(210), Mm(297)
    section.left_margin = section.right_margin = Mm(15)
    section.top_margin, section.bottom_margin = Mm(12.5), Mm(10)
    settings = doc.settings.element
    settings.append(OxmlElement("w:doNotAutoCompressPictures"))
    dpi = settings.find(qn("w14:defaultImageDpi"))
    if dpi is None:
        dpi = OxmlElement("w14:defaultImageDpi")
        settings.append(dpi)
    dpi.set(qn("w14:val"), str(DPI))

    art = doc.styles.add_style("Supplementary artwork", WD_STYLE_TYPE.PARAGRAPH)
    art.font.name, art.font.size = FAMILY, Pt(1)
    fmt = art.paragraph_format
    fmt.alignment = WD_ALIGN_PARAGRAPH.CENTER
    fmt.line_spacing, fmt.space_before, fmt.space_after = 1, Pt(0), Mm(3.4)
    fmt.keep_with_next = True
    caption = doc.styles.add_style("Supplementary legend", WD_STYLE_TYPE.PARAGRAPH)
    caption.font.name, caption.font.size, caption.font.color.rgb = FAMILY, Pt(LEGEND_SIZE), RGBColor(23, 23, 23)
    fmt = caption.paragraph_format
    fmt.keep_together = True
    fmt.space_before, fmt.space_after, fmt.line_spacing = Pt(0), Pt(0), Pt(LEADING)
    fmt.left_indent = fmt.right_indent = Mm(3)
    fmt.alignment = WD_ALIGN_PARAGRAPH.LEFT
    expected = []
    with TemporaryDirectory(dir=folder) as temporary:
        images = Path(artwork_dir or temporary)
        images.mkdir(exist_ok=True, parents=True)
        for number in range(1, len(PANEL_COUNTS) + 1):
            _, title, body = read_plate(number)
            runs = legend_parts(number, title, body)
            png, height = artwork(folder, number, runs, images)
            paragraph = doc.add_paragraph(style=art)
            paragraph.paragraph_format.page_break_before = number > 1
            shape = paragraph.add_run().add_picture(str(png), width=Mm(180), height=Pt(height))
            shape._inline.docPr.set("descr", runs[0][0])
            legend = doc.add_paragraph(style=caption)
            for i, (part, weight) in enumerate(runs):
                legend.add_run((" " if i else "") + part).bold = weight == "bold"
            expected.append(" ".join(part for part, _ in runs))
        output = Path(temporary) / NAME
        doc.save(output)
        check = Document(output)
        assert len(check.inline_shapes) == len(PANEL_COUNTS)
        assert [p.text for p in check.paragraphs if p.text] == expected
        assert all(shape.width == Mm(180) for shape in check.inline_shapes)
        output.replace(folder / NAME)
    return folder / NAME


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("build/supplementary_figures"))
    cli.add_argument("--artwork-dir", type=Path)
    args = cli.parse_args()
    print(build_word(args.out, args.artwork_dir))
