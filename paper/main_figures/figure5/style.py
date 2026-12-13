"""Common layout and frozen inputs for the 180-mm English Vallet panel candidates."""
from datetime import datetime, timezone
from pathlib import Path
import os

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TEAL, PLUM, INK, MUTED, LIGHT = "#007C75","#89536F","#193B40","#4D6569","#D0DEDB"
DATE = datetime(2026,12,7,tzinfo=timezone.utc)
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":6.45,"axes.titlesize":7.2,
    "axes.labelsize":6.4,"xtick.labelsize":5.9,"ytick.labelsize":5.9,
    "axes.edgecolor":LIGHT,"axes.linewidth":.55,"axes.labelcolor":INK,"text.color":INK,
    "xtick.color":MUTED,"ytick.color":MUTED,"xtick.major.width":.5,"ytick.major.width":.5,
    "xtick.major.size":2.2,"ytick.major.size":2.2,"axes.spines.right":False,"axes.spines.top":False,
    "pdf.fonttype":42,"svg.fonttype":"none","svg.hashsalt":"vallet-panel-gallery"})


def sheet(height_mm,letter,title,subtitle=""):
    fig=plt.figure(figsize=(180/25.4,height_mm/25.4),facecolor="white")
    fig.text(2/180,1-3.4/height_mm,letter.lower(),weight="bold",va="center",size=10.2)
    fig.text(8/180,1-3.4/height_mm,title,weight="bold",va="center",size=8.6)
    if subtitle:
        fig.text(8/180,1-7.2/height_mm,subtitle,va="center",size=6.25,color=MUTED)
    fig.add_artist(Line2D([.011,.989],[1-9.4/height_mm]*2,color=LIGHT,lw=.55,transform=fig.transFigure))
    return fig
