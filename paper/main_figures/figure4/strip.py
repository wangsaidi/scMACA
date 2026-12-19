"""Five visual readings of the same eight paired-assay retrieval workflows."""
import matplotlib.colors as colors
from matplotlib.patches import Rectangle
import numpy as np

from strip_style import INK, LIGHT, MUTED, NAMES, PLUM, TEAL, save, sheet, values


LABELS = [name.replace("\n", " ") for name in NAMES]
ENDPOINTS = ["B neighbours among 15", "Partner in top 15"]
DIRECTIONS = ["RNA → ATAC", "ATAC → RNA"]



def mm_label(fig, x, y, text, size=6.4, *, ha="left", color=INK, bold=False):
    height = fig.get_figheight() * 25.4
    fig.text(x / 180, 1 - y / height, text, fontsize=size, va="center", ha=ha,
             color=color, weight="bold" if bold else "normal", linespacing=.97)

def mm_axes(fig, x, y, width, height):
    h = fig.get_figheight() * 25.4
    return fig.add_axes([x / 180, 1 - (y + height) / h, width / 180, height / h])

def butterfly(data,out=None):
    height=22.3
    fig=sheet(height)
    ax=mm_axes(fig,0,0,180,height)
    ax.set(xlim=(0,180),ylim=(height,0))
    ax.axis("off")
    mm_label(fig,58,2.35,"Left   RNA → ATAC",6.15,color=TEAL)
    mm_label(fig,90.5,2.35,"Right   ATAC → RNA",6.15,color=PLUM)
    mm_label(fig,33.5,11.8,"Each side",5.8,ha="right",color=MUTED)
    for e,(title,limit,y) in enumerate([("B neighbours",100,16.1),("Partner in top 15",50,20.1)]):
        mm_label(fig,2.3,y,title,6.05)
        mm_label(fig,33.5,y,f"0–{limit}%",5.85,ha="right",color=MUTED)
        half_width=7.5
        for j,name in enumerate(NAMES):
            center=44.3+j*17.96
            if e==0:
                # At 0.77 scale this gives 6 pt in print. Set leading explicitly
                # to keep descenders inside the header in the final layout.
                lines=name.split("\n")
                for row,line in enumerate(lines):
                    ypos=11.5+(row-(len(lines)-1)/2)*2.18
                    mm_label(fig,center,ypos,line,7.8,ha="center",bold=j==0)
            ax.plot([center-half_width,center+half_width],[y,y],c="#D3DEDC",lw=.65,zorder=1)
            for edge in [center-half_width,center+half_width]:
                ax.plot([edge,edge],[y-.38,y+.38],c="#BDCACA",lw=.43,zorder=1)
            forward,reverse=data[j,e,:]*half_width/limit
            ax.add_patch(Rectangle((center-forward,y-.52),forward,1.04,lw=0,fc=TEAL,zorder=2))
            ax.add_patch(Rectangle((center,y-.52),reverse,1.04,lw=0,fc=PLUM,zorder=2))
            ax.plot([center,center],[y-.91,y+.91],c=INK,lw=.48,zorder=3)
    save(fig,"B24",out)
