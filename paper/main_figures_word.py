"""Assemble main Figures 2–6 and their editable English legends in Word."""
import argparse
from io import BytesIO
from pathlib import Path
import re

import pymupdf
from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor


def assemble(folder):
    doc = Document()
    doc.core_properties.title = "scMACA Figures 2–6"
    doc.core_properties.author = "scMACA authors"
    doc.core_properties.comments = ""
    section = doc.sections[0]
    section.page_width, section.page_height = Mm(210), Mm(297)
    section.left_margin = section.right_margin = Mm(15)
    section.top_margin = section.bottom_margin = Mm(15)
    doc.settings.element.append(OxmlElement("w:doNotAutoCompressPictures"))
    dpi = doc.settings.element.find(qn("w14:defaultImageDpi"))
    if dpi is None:
        dpi = OxmlElement("w14:defaultImageDpi")
        doc.settings.element.append(dpi)
    dpi.set(qn("w14:val"), "600")
    image = doc.styles.add_style("Main figure", WD_STYLE_TYPE.PARAGRAPH)
    image.font.size = Pt(1)
    image.paragraph_format.keep_with_next = True
    image.paragraph_format.space_after = Pt(8)
    image.paragraph_format.line_spacing = 1
    image.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    caption = doc.styles.add_style("Main figure legend", WD_STYLE_TYPE.PARAGRAPH)
    caption.font.name = "Arial"
    caption.font.size = Pt(10)
    caption.font.color.rgb = RGBColor.from_string("171717")
    caption.paragraph_format.keep_together = True
    caption.paragraph_format.space_after = Pt(0)
    caption.paragraph_format.line_spacing = Pt(12.8)
    text = Path(__file__).with_name("main_figure_legends.md").read_text(encoding="utf-8")
    legends = [para for para in text.strip().split("\n\n") if para.startswith("**Figure ")]
    assert len(legends) == 5
    for n, legend in enumerate(legends, 2):
        assert legend.startswith(f"**Figure {n}. ")
        art = doc.add_paragraph(style=image)
        art.paragraph_format.page_break_before = n != 2
        with pymupdf.open(folder / f"Figure_{n}_art.pdf") as pdf:
            pixel = pdf[0].get_pixmap(dpi=600, alpha=False)
            shape = art.add_run().add_picture(BytesIO(pixel.tobytes("png")), width=Mm(180))
            shape._inline.docPr.set("descr", legend.split("**")[1])
        p = doc.add_paragraph(style=caption)
        for i, run in enumerate(re.split(r"\*\*", legend)):
            if run:
                p.add_run(run).bold = bool(i % 2)
    doc.save(folder / "Figures_2-6_EN.docx")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artwork", type=Path, required=True)
    assemble(parser.parse_args().artwork)
