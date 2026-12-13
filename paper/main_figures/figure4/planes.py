"""Draw the reference-composition view (A20) and matching assay planes (B20)."""
import argparse
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as VectorPath
from matplotlib.patches import PathPatch, Polygon, Rectangle
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INK, MUTED, RULE = "#17363C", "#4B6066", "#D5DFDE"
TEAL, ROSE = "#007D77", "#9B4A6C"
TYPES = ["B1 B", "Naive CD20+ B", "Transitional B"]
PALETTE = dict(zip(TYPES+["Other"], ["#7598CE","#12958B","#D39A53","#C8CFD2"]))
SHORT = dict(zip(TYPES+["Other"], ["B1 B","Naive B","Transitional","Other"]))
METHODS = ["scMACA_full","scMACA_centroid","shared_PCA","batch_mean","pooled_PCA",
           "harmony","scanorama","Seurat_CCA"]
NAMES = ["scMACA full","scMACA centroid","Shared input PCs","Batch-mean centring",
         "Pooled PCA","Harmony","Scanorama","Seurat CCA"]
DIR = ["RNA_to_ATAC","ATAC_to_RNA"]
DATE = datetime(2026,12,7,tzinfo=timezone.utc)
W,H=180,119
mpl.rcParams.update({"font.family":"DejaVu Sans","svg.fonttype":"none","pdf.fonttype":42,
                     "svg.hashsalt":"marrow-candidate-two-linked-views"})



class Sheet:
    def __init__(self, ident, title):
        self.fig=plt.figure(figsize=(W/25.4,H/25.4),facecolor="white")
        self.ax=self.fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(H,0),frameon=False)
        self.ax.set_axis_off()
        self.text(1.8,4.1,ident,8.8,color=TEAL,bold=True)
        self.text(11.8,4.0,title,10.0,bold=True)
        self.line(1.8,7.9,178,7.9)
    def text(self,x,y,s,size=6.7,align="left",color=INK,bold=False):
        self.ax.text(x,y,s,fontsize=size,ha=align,va="center",color=color,
                     fontweight="bold" if bold else "normal",zorder=10)
    def line(self,x1,y1,x2,y2,color=RULE,width=.52,style="-",z=2):
        self.ax.plot([x1,x2],[y1,y2],color=color,lw=width,linestyle=style,zorder=z,
                     solid_capstyle="butt")
    def rect(self,x,y,w,h,color):
        self.ax.add_patch(Rectangle((x,y),w,h,facecolor=color,edgecolor="none",zorder=4))
    def points(self,x,y,**kwargs):
        self.ax.scatter(x,y,**kwargs)
    def save(self,dest,ident):
        dest.mkdir(exist_ok=True,parents=True)
        self.fig.savefig(dest/(ident+".pdf"),metadata={"CreationDate":DATE,"ModDate":DATE,
                         "Title":ident+" • Paired human bone marrow retrieval"})
        self.fig.savefig(dest/(ident+".png"),dpi=250)
        plt.close(self.fig)

def plane_view(s,coords,case,records,summary,direction,xL,rank_format="True partner rank  {rank} / {n}"):
    query_assay,ref_assay=direction.split("_to_")
    donor=coords[coords.donor==case.query_donor].set_index(["assay","cell_id"]).sort_index()
    limits=donor[["PC1","PC2"]].agg(["min","max"]).to_numpy()
    a,b=limits
    def project(frame,base):
        uv=(np.asarray(frame)-a)/(b-a)
        return np.column_stack([xL+5+uv[...,0]*43+uv[...,1]*14,
                                base+uv[...,0]*2.8-uv[...,1]*10.2])
    def loc(assay,key,base):
        return project(donor.loc[[(assay,key)],["PC1","PC2"]].to_numpy(),base)[0]
    q=loc(query_assay,case.query_cell_id,27)
    target=loc(ref_assay,case.query_cell_id,51.9)
    for assay,base in ((query_assay,27),(ref_assay,51.9)):
        box=np.array([a,[b[0],a[1]],b,[a[0],b[1]]])
        s.ax.add_patch(Polygon(project(box,base),closed=True,facecolor="#F2F6F5",edgecolor="#BCCAC9",
                               linewidth=.48,zorder=0))
        # All 512 eligible measurements from the same donor appear on each plane.
        xy=project(donor.loc[assay,["PC1","PC2"]],base)
        s.points(xy[:,0],xy[:,1],s=1.6,facecolors="#A3B4B4",edgecolors="none",alpha=.70,zorder=1)
        s.text(xL+4,base-1.2,assay,5.8,"right",MUTED)
    sample=records[(records.direction==direction)&(records.method=="scMACA_full")&(records.seed==1)]
    for r in sample.itertuples():
        ref=loc(ref_assay,r.reference_cell_id,51.9)
        s.line(*q,*ref,color="#5FAFA7",width=.48,z=2)
        s.points(*ref,s=7,facecolors=TEAL,edgecolors="white",linewidths=.23,zorder=4)
    s.line(*q,*target,color=ROSE,width=1.05,style="--",z=5)
    s.points(*target,s=20,marker="D",facecolors="white",edgecolors=ROSE,linewidths=1,zorder=6)
    s.points(*q,s=24,marker="o",facecolors=TEAL,edgecolors="white",linewidths=.55,zorder=7)
    true=int(summary.loc[("scMACA_full",direction,1),"true_pair_rank"])
    s.text(xL+35.8,12.8,direction.replace("_to_"," → ")+"   ·   scMACA",7.55,"center",bold=True)
    label=rank_format.format(rank=true,n=len(donor.loc[ref_assay]))
    s.text(xL+35.8,57.5,label,7.2,"center",ROSE,bold=True)
