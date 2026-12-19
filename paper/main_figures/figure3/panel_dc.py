"""Separate the measured DC distances from their derived silhouette distributions."""
from copy import deepcopy
from pathlib import Path
import io
import re

from lxml import etree as ET
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf as pdf
from redraw_locators import draw_inset, include_svg, INSETS

D = Path(__file__).resolve().parent
PT = 72 / 25.4
W = 180
SVG = "http://www.w3.org/2000/svg"
NAMES = ["scMACA full", "scMACA centroid", "Global PCA", "Batch mean", "Harmony", "Scanorama", "fastMNN", "ClusterMNN"]
PAL = ["#815675","#A9859A","#6A7A82","#A7744D","#6585A0","#1F8178","#839452","#645C7D"]
INK, SUB, LOW, HIGH = "#213B40", "#48636A", "#AC6B48", "#1A8179"
LIMITS = (.39, 1.71)
STYLE = {"font.family":"DejaVu Sans", "font.size":6, "pdf.fonttype":42, "svg.fonttype":"none",
         "svg.hashsalt":"scmaca-dc-distances", "axes.edgecolor":"#A9BCB8", "axes.linewidth":.5,
         "xtick.color":SUB, "ytick.color":SUB}


class Canvas:
    def __init__(self, height):
        self.h = height
        self.fig = plt.figure(figsize=(W/25.4,height/25.4))

    def text(self, x, y, label, size=6.1, bold=False, align="left", color=INK):
        self.fig.text(x/W,1-y/self.h,label,fontsize=size,ha=align,va="center",
                      color=color,fontweight="bold" if bold else "normal")

    def axes(self,x,y,width,height):
        return self.fig.add_axes([x/W,1-(y+height)/self.h,width/W,height/self.h])


def main_distance(rows, tmp):
    c = Canvas(47)
    c.text(2.2,3,"c",8.5,True)
    c.text(8.3,3,"Separation of dendritic cells annotated only in ATAC",7.1,True)
    c.text(3,8.6,"193 DCs / 4,344 ATAC cells",5.95,True,color="#835D7D")
    c.text(178,3,"Normalised mean distances · seed 1",6.0,align="right",color=SUB)
    short = ["scMACA¹","Global PCA","Batch mean","Harmony","Scanorama","fastMNN","ClusterMNN"]
    for j,(name,label) in enumerate(zip([NAMES[0],*NAMES[2:]],short)):
        x = 49.5 + 18.7*j
        group = rows.loc[(1,name)]
        a,b = group.iloc[:,0].to_numpy(), group.iloc[:,1].to_numpy()
        assert np.all((np.r_[a,b] >= LIMITS[0]) & (np.r_[a,b] <= LIMITS[1]))
        c.text(x+8.1,10.1,label,5.75,True,"center")
        ax = c.axes(x,14.4,16.2,16.2)
        ax.set(xlim=LIMITS,ylim=LIMITS,aspect="equal",facecolor="#F8FAF8")
        ax.plot(LIMITS,LIMITS,c="#849C98",lw=.6,ls=(0,(2,1.5)))
        ax.scatter(a,b,c=np.where(b<a,LOW,HIGH),s=3.0,lw=0,alpha=.79)
        for set_ticks in (ax.set_xticks, ax.set_yticks):
            set_ticks([.4, 1, 1.7], ["0.4", "1", "1.7"])
        ax.tick_params(labelsize=5.1, width=.4, length=1.2, pad=.8,
                       left=True, bottom=True, labelleft=(j == 0), labelbottom=(j == 0))
        c.text(x+8.1,36.1,f"{sum(b<a)}/193",5.9,True,"center",LOW if sum(b<a) else HIGH)
    c.text(49.5,40.4,"Another type is closer below the diagonal",5.7,color=LOW)
    c.text(178,40.4,"x, mean distance to other DCs     y, lowest mean distance to another type",5.7,align="right",color=SUB)
    c.text(3,44.0,"¹ Full and centroid equal the shared input PCs.",5.65,color=SUB)
    # Draw the fixed input-PC view from the original ATAC coordinates.
    buff = io.BytesIO()
    c.fig.savefig(buff,format="pdf",metadata={"CreationDate":None,"ModDate":None})
    inset = draw_inset(2, tmp)
    destination = INSETS[2][-1]
    with pdf.open(inset.with_suffix(".pdf")) as src,pdf.open(stream=buff.getvalue(),filetype='pdf') as out:
        out[0].show_pdf_page(destination,src,0)
        out.save(tmp/"Panel_C.pdf",garbage=4,deflate=True,no_new_id=True)
    buff = io.BytesIO()
    c.fig.savefig(buff,format="svg",metadata={"Date":None})
    root=ET.fromstring(buff.getvalue())
    include_svg(root, inset.with_suffix(".svg"), destination)
    ET.ElementTree(root).write(str(tmp/"Panel_C.svg"),encoding="utf-8",xml_declaration=True)
    plt.close(c.fig)


def draw(tmp):
    frame=pd.read_csv(D/"data/C_DC_distances.csv")
    rows=frame.set_index(["seed","workflow","archive_index"]).sort_index()
    a,b,sil=rows.to_numpy().T
    np.testing.assert_allclose((1+(b-a)/np.maximum(a,b))/2,sil,rtol=0,atol=3e-8)
    for seed in (1,18):
        np.testing.assert_array_equal(rows.loc[(seed,NAMES[0])],rows.loc[(seed,NAMES[1])])
    with mpl.rc_context(STYLE):
        main_distance(rows,tmp)
