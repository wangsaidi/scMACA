"""Draw the B-lineage portion of Figure 4 from frozen query and reference IDs."""
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm, SymLogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as Curve
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
SHARED = SOURCE = HERE/'data'
WIDTH, HEIGHT = 180, 112
INK, MUTED, RULE = "#17363C", "#4B6066", "#D0DCDA"
TEAL, OCHRE, PLUM = "#007D77", "#AF7046", "#815681"
DIRECTIONS = ["RNA_to_ATAC", "ATAC_to_RNA"]
ASSAY_LABELS = ["RNA → ATAC", "ATAC → RNA"]
BANDS = ["0", "1–7", "8–14", "15"]
BAND_COLOURS = ["#CCD2D1", "#CE9E6D", "#70AAA8", "#16675E"]
HEAT = LinearSegmentedColormap.from_list("query_share", ["#F2F5F3", "#B0D3C7", "#4F9D8F", "#105754"])
CHANGE = LinearSegmentedColormap.from_list("neighbour_difference", [OCHRE, "#DEC09F", "#F8F8F2", "#92C9BD", TEAL])
COUNT_NORM = PowerNorm(.42, vmin=0, vmax=35.)
DIFF_NORM = SymLogNorm(linthresh=1, vmin=-15, vmax=15, base=3)
DATE = datetime(2026,12,7,tzinfo=timezone.utc)
TITLE = "B-lineage retrieval by query assay"
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":6, "pdf.fonttype":42,
                     "svg.fonttype":"none", "svg.hashsalt":"paired-B-neighbour-figure4",
                     "axes.edgecolor":RULE, "axes.labelcolor":MUTED, "axes.linewidth":.45,
                     "xtick.color":MUTED,"ytick.color":MUTED, "xtick.labelsize":5.55,"ytick.labelsize":5.55,
                     "xtick.major.size":1.5,"ytick.major.size":1.5, "xtick.major.width":.5,"ytick.major.width":.5})


class Artwork:
    def __init__(self):
        self.fig = plt.figure(figsize=(WIDTH/25.4, HEIGHT/25.4), facecolor="white")

    def box(self, x, top, width, height):
        return self.fig.add_axes([x/WIDTH, 1-(top+height)/HEIGHT, width/WIDTH, height/HEIGHT])

    def text(self, x, y, s, *, size=6.4, align="left", color=INK, bold=False, rotation=0):
        return self.fig.text(x/WIDTH, 1-y/HEIGHT, s, va="center", ha=align, color=color,
                             fontsize=size, fontweight="bold" if bold else "normal", rotation=rotation)

    def rule(self, x1, x2, y, *, tone=RULE, width=.5):
        self.fig.add_artist(Line2D([x1/WIDTH,x2/WIDTH], [1-y/HEIGHT]*2,
                                   transform=self.fig.transFigure, color=tone, lw=width))

    def swatch(self, x, y, colour, label):
        self.fig.add_artist(Rectangle((x/WIDTH,1-(y+.8)/HEIGHT),1.8/WIDTH,1.6/HEIGHT,
                                      transform=self.fig.transFigure, facecolor=colour, edgecolor="none"))
        self.text(x+2.6, y, label, size=5.9, color=MUTED)


def load():
    table = pd.read_csv(SHARED/"nuclei.csv.gz")
    b = table[(table.seed==1)&table.is_B].copy()
    counts = b.pivot(index=["donor","cell_id"],columns=["method","direction"], values="B_in_top15").astype(int)
    assert len(counts)==693 and counts.index.get_level_values("donor").nunique()==10
    donor_id = counts.index.get_level_values("donor").to_series(index=counts.index)
    weights = (0.1/donor_id.groupby(donor_id).transform("size")).to_numpy()
    means = pd.read_csv(SOURCE/"cohort.csv").query("seed == 1").set_index(["method","direction"])
    np.testing.assert_allclose(np.average(counts,axis=0,weights=weights)/15,
                               means.loc[counts.columns,"B_fraction"],rtol=0,atol=2e-9)
    pcs = pd.read_csv(SHARED/"pc_views.csv.gz")
    traced = pd.read_csv(SOURCE/"ranked_neighbours.csv").query("seed == 1")
    assert len(pcs)==10098 and traced.query_cell_id.nunique()==1
    return counts,weights,pcs,traced


def axes_pc(ax, xlim, ylim, xticks, yticks, left):
    ax.set(xlim=xlim,ylim=ylim,xticks=xticks,yticks=yticks)
    ax.tick_params(pad=1.1,labelleft=left)
    ax.set_aspect("equal",adjustable="box")
    for side in ("top","right"):
        ax.spines[side].set_visible(False)


def overview(art,counts,pc,traced):
    art.text(1.6,12.1,"Change in B-neighbour count",size=7.65,bold=True)
    xlim=(pc.PC1.min()-1.5,pc.PC1.max()+1.5)
    ylim=(pc.PC2.min()-1.5,pc.PC2.max()+1.5)
    sample=traced.query_cell_id.iloc[0]
    for j,(direction,x) in enumerate(zip(DIRECTIONS,[7.9,40.2])):
        frame=pc[pc.assay==direction.split("_")[0]].set_index("cell_id")
        queries=frame.loc[counts.index.get_level_values("cell_id")]
        delta=(counts["scMACA_full",direction]-counts["batch_mean",direction]).to_numpy()
        order=np.argsort(np.abs(delta),kind="stable")
        ax=art.box(x,19.4,27.9,27.3)
        ax.scatter(frame.PC1,frame.PC2,s=.46,c="#DCE3E2",lw=0)
        ax.scatter(queries.PC1.iloc[order],queries.PC2.iloc[order],s=2.35,c=delta[order],
                   cmap=CHANGE,norm=DIFF_NORM,edgecolors="#617373",linewidth=.09)
        ax.scatter(frame.loc[sample,"PC1"],frame.loc[sample,"PC2"],marker="D",s=11,
                   facecolor="none",edgecolor=INK,linewidth=.6,zorder=5)
        axes_pc(ax,xlim,ylim,[-10,10,30],[-10,0,10,20],True)
        art.text(x+13.95,17.2,ASSAY_LABELS[j],size=6.5,align="center",bold=True)
    art.text(1.8,33,"PC2",size=5.7,align="center",rotation=90,color=MUTED)
    art.text(37.7,49.2,"Input PC1",size=5.85,align="center",color=MUTED)
    art.text(2.0,52.6,"scMACA − batch mean",size=6.1,color=MUTED)
    cb=art.fig.colorbar(mpl.cm.ScalarMappable(norm=DIFF_NORM,cmap=CHANGE),cax=art.box(38,51.4,29,1.55),
                        orientation="horizontal",ticks=[-15,-3,0,3,15])
    cb.outline.set_visible(False)
    cb.ax.tick_params(pad=.4,length=.9,labelsize=5.4)
    cb.ax.set_xticklabels(["−15","−3","0","3","15"])


def example_views(art,pc,traced):
    art.text(78.8,12.1,"Naive CD20+ B cell (donor 6)",size=7.65,bold=True)
    pair_methods=["scMACA_full","Seurat_CCA"]
    tracked=traced[traced.method.isin(pair_methods)]
    idx=pc.set_index("fit_id")
    all_ids=pd.unique(pd.concat([tracked.query_fit_id,tracked.reference_fit_id],ignore_index=True))
    all_pc=idx.loc[all_ids,["PC1","PC2"]]
    limits=[(all_pc[c].min()-1.25,all_pc[c].max()+1.25) for c in all_pc]
    for mi,(method,group_x) in enumerate(zip(pair_methods,[78.4,131.2])):
        art.text(group_x+24.4,16.2,["scMACA","Seurat CCA"][mi],size=6.55,align="center",bold=True)
        art.rule(group_x+2.1,group_x+47,18,tone="#DEE4E3",width=.45)
        for j,d in enumerate(DIRECTIONS):
            x=group_x+3.5+j*24
            ax=art.box(x,22.8,21.8,22.7)
            rows=tracked[(tracked.method==method)&(tracked.direction==d)].sort_values("rank")
            ref=idx.loc[rows.reference_fit_id]; q=idx.loc[rows.query_fit_id.iloc[0]]
            bg=pc[(pc.donor==q.donor)&(pc.assay==rows.reference_assay.iloc[0])]
            ax.scatter(bg.PC1,bg.PC2,s=.85,c="#DDE4E2",lw=0)
            for (_,r),flag in zip(ref.iterrows(),rows.reference_is_B):
                col=TEAL if flag else OCHRE
                ax.plot([q.PC1,r.PC1],[q.PC2,r.PC2],color=col,linewidth=.48,alpha=.73)
                ax.scatter(r.PC1,r.PC2,s=5.6,facecolor=col,edgecolor="white",linewidth=.21,zorder=4)
            ax.scatter(q.PC1,q.PC2,s=12,marker="D",facecolor=INK,edgecolor="white",linewidth=.30,zorder=5)
            ax.text(.91 if mi == 1 else .98, .025, f"{int(rows.reference_is_B.sum())}/15 B",size=5.95,ha="right",va="bottom",
                    transform=ax.transAxes,color=INK,bbox=dict(fc="white",ec="none",pad=.1))
            axes_pc(ax,*limits,[-10,0,10],[-10,0],j==0)
            art.text(x+10.9,20.4,ASSAY_LABELS[j],size=5.85,align="center",color=MUTED)
    art.text(78.8,52.7,"◆  Query nucleus",size=5.9,color=INK)
    art.swatch(101,52.7,TEAL,"B reference")
    art.swatch(122.3,52.7,OCHRE,"Other reference")
    art.text(75.8,34.2,"PC2",size=5.7,align="center",rotation=90,color=MUTED)
    art.text(128.1,49.2,"Input PC1",size=5.85,align="center",color=MUTED)


def count_comparison(art,counts,weights):
    art.text(1.6,62.2,"B neighbours in the top 15",size=7.65,bold=True)
    sheets={}
    for j,(d,x) in enumerate(zip(DIRECTIONS,[9.4,48.2])):
        a=counts["batch_mean",d].to_numpy()
        b=counts["scMACA_full",d].to_numpy()
        table=np.zeros((16,16)); np.add.at(table,(b,a),100*weights)
        assert np.isclose(table.sum(),100)
        sheets[d]=table.tolist()
        side=22.2
        top=76.2
        ax=art.box(x,top,side,side)
        masked=np.ma.masked_where(table==0,table)
        ax.imshow(masked,cmap=HEAT,norm=COUNT_NORM,interpolation="none",
                  origin="lower",extent=[-.5,15.5,-.5,15.5])
        ax.plot([-.5,15.5],[-.5,15.5],color="#6D837F",ls=":",lw=.58)
        ax.set(xticks=[0,5,10,15],yticks=[0,5,10,15],xlim=(-.5,15.5),ylim=(-.5,15.5))
        ax.tick_params(left=True, labelleft=True, pad=1)
        top_ax=art.box(x,70.6,side,4.9)
        top_ax.bar(np.arange(16),table.sum(axis=0),color=OCHRE,width=.86,linewidth=0)
        top_ax.set(xlim=(-.5,15.5),ylim=(0,40))
        top_ax.axis("off")
        right=art.box(x+side+.6,top,4.9,side)
        right.barh(np.arange(16),table.sum(axis=1),color=TEAL,height=.86,linewidth=0)
        right.set(xlim=(0,40),ylim=(-.5,15.5))
        right.axis("off")
        art.text(x+side/2,67.3,ASSAY_LABELS[j],align="center",size=6.5,bold=True)
    art.text(2.3,86.7,"scMACA",size=6.2,align="center",color=INK,rotation=90)
    art.text(39.0,103.4,"Batch mean",size=6.2,align="center",color=INK)
    art.text(2.0,108.0,"B queries (%)",size=6.0,color=MUTED)
    cb=art.fig.colorbar(mpl.cm.ScalarMappable(norm=COUNT_NORM,cmap=HEAT),cax=art.box(27,106.9,21,1.35),
                        orientation="horizontal",ticks=[0,5,35])
    cb.outline.set_visible(False); cb.ax.tick_params(pad=.35,length=.6,labelsize=5.45)
    art.text(53.1,107.9,"Marginal bars 0–40%",size=5.8,color=MUTED)
    return sheets


def flow(art,counts,weights):
    art.text(86.6,62.2,"B neighbours by query assay",size=7.65,bold=True)
    evidence={}
    for method,lab,x in zip(["scMACA_full","batch_mean","Seurat_CCA"],
                            ["scMACA","Batch mean","Seurat CCA"],[87.1,118.6,150.1]):
        width=26.9
        art.text(x+width/2,67.3,lab,size=6.6,align="center",bold=True)
        ax=art.box(x,71.2,width,27.7)
        groups=np.array([np.digitize(counts[method,d].to_numpy(),[.5,7.5,14.5]) for d in DIRECTIONS])
        table=np.zeros((4,4)); np.add.at(table,(groups[0],groups[1]),weights)
        assert abs(table.sum()-1)<1e-12
        evidence[method]=table.tolist()
        gap=.027
        axis_starts=[np.r_[0,np.cumsum(values)[:-1]]+gap*np.arange(4)
                     for values in (table.sum(axis=1),table.sum(axis=0))]
        left,right=axis_starts
        carry=right.copy()
        for i in range(4):
            origin=left[i]
            for k in range(4):
                v=table[i,k]
                if v==0: continue
                y=carry[k]
                verts=[(.035,origin),(.44,origin),(.56,y),(.965,y),(.965,y+v),
                       (.56,y+v),(.44,origin+v),(.035,origin+v),(.035,origin)]
                ax.add_patch(PathPatch(Curve(verts,[1,4,4,4,2,4,4,4,79]),facecolor=BAND_COLOURS[k],
                                       edgecolor="white",lw=.17,alpha=.86))
                origin+=v;carry[k]+=v
            ax.add_patch(Rectangle((0,left[i]),.033,table[i].sum(),facecolor=BAND_COLOURS[i],edgecolor="none"))
        for k in range(4):
            ax.add_patch(Rectangle((.967,right[k]),.033,table[:,k].sum(),facecolor=BAND_COLOURS[k],edgecolor="none"))
        ax.set(xlim=(0,1),ylim=(1+3*gap,0));ax.axis("off")
        art.text(x,101.1,"RNA",size=5.95,color=MUTED)
        art.text(x+width,101.1,"ATAC",size=5.95,color=MUTED,align="right")
    art.text(86.8,106.0,"B neighbours (of 15)",size=6.0,color=MUTED)
    for x,c,lab in zip([114.7,124.1,136.8,150.6],BAND_COLOURS,BANDS):
        art.swatch(x,106.0,c,lab)
    return evidence


def draw(out):
    out.mkdir(parents=True,exist_ok=True)
    counts,weights,pc,traced=load()
    art=Artwork()
    art.text(2.0,4.2,"a",size=10.8,bold=True)
    art.text(7.1,4.2,TITLE,size=9.4,bold=True)
    art.text(178.4,4.4,"693 B nuclei · 10 donors     scMACA returned input PCs at both seeds (0 links)",size=6.3,color=MUTED,align="right")
    art.rule(1.4,178.4,7.5)
    overview(art,counts,pc,traced)
    example_views(art,pc,traced)
    art.rule(1.4,178.4,58.)
    joint=count_comparison(art,counts,weights)
    flows=flow(art,counts,weights)
    for suffix in ["pdf","svg","png"]:
        meta=({"CreationDate":DATE,"ModDate":DATE,"Title":TITLE}
              if suffix=="pdf" else {"Date":"2026-12-07"} if suffix=="svg" else {})
        art.fig.savefig(out/f"panel_a.{suffix}",dpi=300,metadata=meta)
    plt.close(art.fig)
