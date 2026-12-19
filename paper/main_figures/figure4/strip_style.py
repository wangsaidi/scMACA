"""Shared source data, physical dimensions and export settings for Figure 4b strip choices."""
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ART=HERE
PRIMARY=HERE/'data/cohort_outcomes.csv'
METHODS = ["scMACA_full", "scMACA_centroid", "shared_PCA", "batch_mean", "pooled_PCA", "harmony", "scanorama", "Seurat_CCA"]
NAMES = ["scMACA\nfull", "scMACA\ncentroid", "Shared\ninput PCs", "Batch-mean\ncentring", "Pooled\nPCA", "Harmony", "Scanorama", "Seurat\nCCA"]
DIRS = ["RNA_to_ATAC", "ATAC_to_RNA"]
ENDS = ["B_neighbours_percent", "true_partner_top15_percent"]
TEAL, PLUM, INK, MUTED, LIGHT = "#007C75", "#805675", "#193B40", "#4D6367", "#D6E1DF"
DATE = datetime(2026,12,7,tzinfo=timezone.utc)
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":6.4, "axes.titlesize":7.1,
                     "axes.labelsize":6.3, "xtick.labelsize":5.9, "ytick.labelsize":5.9,
                     "text.color":INK,"axes.labelcolor":INK,"axes.edgecolor":LIGHT,
                     "xtick.color":MUTED,"ytick.color":MUTED, "axes.linewidth":.5,
                     "svg.fonttype":"none","pdf.fonttype":42,"svg.hashsalt":"within-donor-choices"})


def values(seed=1):
    table = pd.read_csv(PRIMARY).query("seed == @seed")
    table = table.set_index(["method","direction"]).loc[pd.MultiIndex.from_product([METHODS,DIRS]), ENDS]
    assert len(table)==16 and table.notna().all().all()
    return table.to_numpy().reshape(8,2,2).transpose(0,2,1)


def sheet(height_mm, *, seeds="seed 1"):
    fig = plt.figure(figsize=(180/25.4, height_mm/25.4), facecolor="white")
    def label(x,y,s,size,ha="left",weight="normal",c=INK):
        fig.text(x/180,1-y/height_mm,s,size=size,ha=ha,va="center",weight=weight,color=c)
    label(2.2,2.35,"Within-donor retrieval",8.35,weight="bold")
    label(177.8,2.35,f"10 donors  ·  {seeds}",6.6,"right",c=MUTED)
    label(2.2,6.15,"693 B-lineage nuclei  ·  5,049 paired nuclei",6.4,c=MUTED)
    label(177.8,6.15,"scMACA kept no cross-assay metatype links at either seed.",6.3,"right",c=MUTED)
    fig.add_artist(Line2D([.012,.988],[1-8.35/height_mm]*2,transform=fig.transFigure,color=LIGHT,lw=.55))
    return fig


def save(fig,code,out=None):
    directory=ART if out is None else out
    directory.mkdir(parents=True,exist_ok=True)
    fig.savefig(directory/f"{code}.pdf",metadata={"Title":f"{code} · Within-donor retrieval","CreationDate":DATE,"ModDate":DATE})
    fig.savefig(directory/f"{code}.svg",metadata={"Date":"2026-12-07"})
    fig.savefig(directory/f"{code}.png",dpi=190)
    plt.close(fig)
