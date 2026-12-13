"""Assemble the selected marrow panels and their shared workflow comparison."""
import argparse
import copy
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET

import matplotlib as mpl
import pandas as pd
import pymupdf


HERE = Path(__file__).resolve().parent
MM = 72 / 25.4
WIDTH = 180
FIGURE_TITLE = "B-lineage and same-nucleus retrieval in paired marrow RNA and ATAC profiles"

METHODS = [
    ("scMACA_full", "scMACA\nfull"), ("scMACA_centroid", "scMACA\ncentroid"),
    ("shared_PCA", "Shared\ninput PCs"), ("batch_mean", "Batch-mean\ncentring"),
    ("pooled_PCA", "Pooled\nPCA"), ("harmony", "Harmony"),
    ("scanorama", "Scanorama"), ("Seurat_CCA", "Seurat\nCCA")]
METRICS = [("B_neighbours_percent", "B neighbours", 100), ("true_partner_top15_percent", "Partner in top 15", 50)]
DIRECTIONS = ["RNA_to_ATAC", "ATAC_to_RNA"]





def join_pdf(parts, dest):
    sizes = []
    for src, gap in parts:
        with pymupdf.open(src.with_suffix(".pdf")) as doc:
            assert len(doc)==1
            box=doc[0].rect
            assert abs(box.width/MM-WIDTH)<.15, (src,box.width/MM)
            sizes.append((WIDTH*MM*box.height/box.width, gap*MM))
    height = sum(h+g for h,g in sizes)
    combined=pymupdf.open()
    page=combined.new_page(width=WIDTH*MM,height=height)
    y=0
    for (src,_),(h,g) in zip(parts,sizes):
        with pymupdf.open(src.with_suffix(".pdf")) as doc:
            page.show_pdf_page(pymupdf.Rect(0,y,WIDTH*MM,y+h),doc,0)
        y+=h+g
    combined.set_metadata({"title":f"Figure 4. {FIGURE_TITLE}"})
    combined.save(dest/"Figure_4.pdf",garbage=4,deflate=True,no_new_id=True)


    combined.close()
    return sizes

def draw(stage):
    for panel in ("a", "b", "strip"):
        subprocess.run([sys.executable, "-B", str(HERE/"data_figure.py"), panel, str(stage)], check=True)
    join_pdf([(stage/"panel_a",1.2), (stage/"panel_b",.6), (stage/"B24",0)],stage)


if __name__ == "__main__":
    panel, out = sys.argv[1], Path(sys.argv[2])
    if panel == "a":
        from panel_a import draw
        draw(out)
    elif panel == "b":
        from panel_b import render
        render(out)
    elif panel == "strip":
        from strip import butterfly, values
        butterfly(values(1),out)
