"""Draw the three fixed cell-line library maps from all 9,531 PC coordinates."""
import csv
import gzip
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
import numpy as np

HERE = Path(__file__).resolve().parent
W, H = 183, 178
INK = "#172B35"
SUB = "#415560"
GREY = "#73848A"
RULE = "#C7D1D1"
TEAL = "#096E70"
TEAL_D = "#07575B"
TEAL_PALE = "#D6ECE8"
PLUM = "#865D86"
LOSS = "#B64A2C"
UNFILLED = "#E7EBED"
WHITE = "#FFFFFF"


def draw():
    src = HERE / "data"
    def rows(file):
        with (src/file).open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))

    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":7.1,
        "svg.fonttype":"none", "svg.hashsalt":"scmaca-fig2-review", "pdf.fonttype":42,
        "axes.unicode_minus":False, "lines.solid_capstyle":"round",
        "axes.facecolor":"white", "savefig.facecolor":"white", "hatch.linewidth":0.38})
    fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=130,facecolor="white")
    FigureCanvasAgg(fig)
    ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis("off")
    def txt(x,y,s,sz=7.2,color=INK,weight="normal",align="left",**kw):
        return ax.text(x,y,s,fontsize=sz,color=color,ha=align,va="center",
                       fontweight=weight,**kw)
    def ln(x1,y1,x2,y2,c=RULE,lw=.65,**kw):
        return ax.plot([x1,x2],[y1,y2],color=c,lw=lw,**kw)[0]
    def dot(x,y,sz,c,marker="o",edge=None,lw=.7,z=4):
        ax.scatter([x],[y],s=sz,marker=marker,facecolors=c,edgecolors=edge or c,linewidths=lw,zorder=z)
    def small(x,y,label):
        txt(x,y,label,7.5,INK,"bold")
    small(5,16,"Cell lines in the input PC space")
    with gzip.open(src/"panel_a_coordinates.csv.gz","rt",encoding="utf8",newline="") as f:
        pc=list(csv.DictReader(f))
    ns=rows("panel_a_libraries.csv")
    dot(5.9,22.2,13,TEAL); txt(8.5,22.3,"293T",6.4,SUB)
    dot(22.6,22.2,12,PLUM,"s"); txt(25.3,22.3,"Jurkat",6.4,SUB)
    txt(47,22.3,"Shared axes · all 9,531 cells",6.3,SUB)
    xp=np.array([float(r["pc1"]) for r in pc]); yp=np.array([float(r["pc2"]) for r in pc])
    lib=np.array([r["library"] for r in pc]); typ=np.array([r["cell_type"] for r in pc])
    for i,(x,lab) in enumerate(zip((6.2,34.2,62.2),("293T only","Jurkat only","Mixed"))):
        w,h=23.3,23.3
        a=fig.add_axes([x/W,1-(27.4+h)/H,w/W,h/H])
        a.set_xlim(-22.5,24);a.set_ylim(-16.5,30);a.set_aspect("equal")
        for ct,color,mark in (("293t",TEAL,"o"),("jurkat",PLUM,"s")):
            take=(lib==str(i))&(typ==ct)
            a.scatter(xp[take],yp[take],s=.74,c=color,marker=mark,alpha=.31,linewidths=0)
        for k,sp in a.spines.items():
            sp.set_color(RULE);sp.set_linewidth(.55);sp.set_visible(k in ("left","bottom"))
        a.set_xticks([]);a.set_yticks([])
        if i==0:
            a.text(.96,.04,"PC1",ha="right",va="bottom",transform=a.transAxes,
                   fontsize=5.9,color=SUB)
        txt(x+w/2,54.6,lab,7,INK,"bold","center")
        num=next(int(r["library_total"]) for r in ns if r["library"]==str(i))
        txt(x+w/2,59.1,f"{num:,} cells",6.4,SUB,align="center")
    txt(4.1,38.4,"PC2",5.8,SUB,align="center",rotation=90)
    return fig
