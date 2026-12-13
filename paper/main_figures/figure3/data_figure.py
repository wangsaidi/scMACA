"""Rebuild the English Figure 3 from the fixed input coordinates, neighbour lists and protein measurements."""

from pathlib import Path
from copy import deepcopy
import argparse
import html
import json
import re
import shutil
import tempfile

from lxml import etree as E
from PIL import Image
import pymupdf as pdf
from panels_ab import main as original_ab
import panel_dc
import protein

D = Path(__file__).resolve().parent
PT = 72/25.4
SVG = "http://www.w3.org/2000/svg"
TITLE = "B-cell neighbours and dendritic-cell separation in unpaired blood RNA and ATAC profiles"


def include_svg(root, path, height, offset, key):
    layer = deepcopy(E.parse(str(path)).getroot())
    for child in list(layer):
        if child.tag == f"{{{SVG}}}metadata":
            layer.remove(child)
    layer.attrib.update({"x":"0", "y":str(offset), "width":str(180 * PT), "height":str(height), "overflow":"hidden"})
    ids = {e.get("id"):f"{key}_{e.get('id')}" for e in layer.iter() if e.get("id")}
    for e in layer.iter():
        for k,v in list(e.attrib.items()):
            if k=="id": e.set(k,ids[v])
            elif k.endswith("href") and v.startswith("#"): e.set(k,"#"+ids[v[1:]])
            elif "url(#" in v: e.set(k,re.sub(r"url\(#([^)]+)\)",lambda m:"url(#"+ids[m[1]]+")",v))
    root.append(layer)


def compose(stem, pieces, gap, title):
    heights=[]
    for path in pieces:
        with pdf.open(path.with_suffix(".pdf")) as doc:
            assert len(doc)==1 and abs(doc[0].rect.width-180*PT)<.005
            heights.append(doc[0].rect.height)
    height=sum(heights)+gap*(len(pieces)-1)
    width=180*PT
    root=E.Element(f"{{{SVG}}}svg",nsmap={None:SVG,"xlink":"http://www.w3.org/1999/xlink"},
                   width="180mm",height=f"{height/PT:g}mm",viewBox=f"0 0 {width} {height}")
    E.SubElement(root,f"{{{SVG}}}title").text=title
    E.SubElement(root,f"{{{SVG}}}rect",x="0",y="0",width=str(width),height=str(height),fill="white")
    with pdf.open() as combined:
        page=combined.new_page(width=width,height=height)
        offset=0.
        for i,(piece,h) in enumerate(zip(pieces,heights)):
            if i and gap:
                y=offset-gap/2
                page.draw_line((2.2*PT,y),(177.8*PT,y),color=(.80,.85,.83),width=.40)
                E.SubElement(root,f"{{{SVG}}}line",x1=str(2.2*PT),x2=str(177.8*PT),
                             y1=str(y),y2=str(y),stroke="#CCD9D4",attrib={"stroke-width":".4"})
            with pdf.open(piece.with_suffix(".pdf")) as src:
                page.show_pdf_page(pdf.Rect(0,offset,width,offset+h),src,0)
            include_svg(root,piece.with_suffix(".svg"),h,offset,f"part{i+1}")
            offset+=h+gap
        combined.set_metadata({"title":title})
        combined.save(stem.with_suffix(".pdf"),garbage=4,deflate=True,no_new_id=True)
        assert not page.get_images(full=True)
        pixmap=page.get_pixmap(dpi=300,alpha=False)
        image=Image.frombytes("RGB",(pixmap.width,pixmap.height),pixmap.samples)
        image.save(stem.with_suffix(".png"),dpi=(300,300))
        if stem.name=="Figure_3":
            image.thumbnail((1200,1800),Image.Resampling.LANCZOS)
            image.save(stem.parent/"Preview.png")
    E.ElementTree(root).write(str(stem.with_suffix(".svg")),encoding="utf-8",xml_declaration=True)



def draw(stage):
    base=stage/'panels'
    original_ab(base)
    protein.draw(stage)
    panel_dc.draw(stage)
    combined=stage/'protein_panel'
    compose(combined,[base/'Panel_B',stage/'Protein_comparison'],0,'CD19 and CD20 in B-cell queries and their neighbours')
    compose(stage/'Figure_3',[base/'Panel_A',combined,stage/'Panel_C'],2*PT,TITLE)
