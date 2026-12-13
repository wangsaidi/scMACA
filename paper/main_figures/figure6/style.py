"""Figure 6 artwork dimensions and typography, shared across the four series."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent

INK, MUTED, LIGHT="#17343A", "#4D6669", "#CFDCDA"
TEAL, PLUM, GOLD, BLUE="#007A74", "#89536F", "#A86932", "#476E99"
matplotlib.rcParams.update({"font.family":"DejaVu Sans","font.size":6.5,"axes.titlesize":7.25,
    "axes.labelsize":6.4,"xtick.labelsize":5.9,"ytick.labelsize":5.9,"axes.spines.right":False,
    "axes.spines.top":False,"axes.linewidth":.55,"axes.edgecolor":"#B9C9C7","text.color":INK,
    "axes.labelcolor":INK,"xtick.color":MUTED,"ytick.color":MUTED,"xtick.major.width":.5,
    "ytick.major.width":.5,"xtick.major.size":2.2,"ytick.major.size":2.2,"svg.fonttype":"none",
    "svg.hashsalt":"scMACA-Fig6-choices","pdf.fonttype":42,"pdf.compression":6})


def label(fig,x,y,text,size=6.3,**kwargs):
    width,height=fig.get_size_inches()*25.4
    kwargs.setdefault("va","center")
    if "c" in kwargs and "color" not in kwargs: kwargs["color"]=kwargs.pop("c")
    if "bold" in kwargs and kwargs.pop("bold"):kwargs["weight"]="bold"
    return fig.text(x/width,1-y/height,text,fontsize=size,**kwargs)

def ax(fig,x,y,w,h):
    width,height=fig.get_size_inches()*25.4
    a=fig.add_axes([x/width,1-(y+h)/height,w/width,h/height])
    a.tick_params(pad=1.8)
    return a
