"""Draw the paired-nucleus panel from frozen marrow retrievals and the selected B20 planes."""
from pathlib import Path
import argparse
from datetime import datetime, timezone
import importlib.util
import json

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch

HERE = Path(__file__).resolve().parent
import planes
DATA = HERE / 'data'
W, H = 180, 120
DIRECTIONS = ["RNA_to_ATAC","ATAC_to_RNA"]
F, C = "scMACA_full", "Seurat_CCA"
COLOURS = {F:"#007D77", C:"#9B4A6C"}
METHOD_NAME = {F:"scMACA", C:"Seurat CCA"}
INK, GREY, LIGHT = "#17363C", "#476167", "#CCD9D8"
GOLD = "#BE8749"
SEQ = LinearSegmentedColormap.from_list("local_recall",["#ECF2F0", "#99CBC0", "#409791", "#0E5958"])
DIV = LinearSegmentedColormap.from_list("paired_difference",["#A05377","#F1F0ED","#007F78"])
mpl.rcParams.update({"font.family":"DejaVu Sans", "pdf.fonttype":42, "svg.fonttype":"none",
                     "svg.hashsalt":"scmaca_b_marrow_fusion", "axes.linewidth":.44,
                     "axes.edgecolor":LIGHT, "axes.labelcolor":INK, "xtick.color":GREY,
                     "ytick.color":GREY, "xtick.major.width":.4, "ytick.major.width":.4})
MM = 72/25.4


class Sheet(planes.Sheet):
    def __init__(self, height=H):
        self.height=height
        self.fig=plt.figure(figsize=(W/25.4,height/25.4),facecolor="white")
        self.ax=self.fig.add_axes([0,0,1,1],xlim=(0,W),ylim=(height,0),frameon=False)
        self.ax.set_axis_off()

    def axes(self, x,y,w,h):
        return self.fig.add_axes([x/W,1-(y+h)/self.height,w/W,h/self.height])

    def scale(self,x,y,w,palette,vmin,vmax):
        values=np.linspace(0,1,80)
        for i,v in enumerate(values):
            self.rect(x+w*i/80,y,w/80+.015,1.1,palette(v))
        self.text(x-.9,y+.55,vmin,5.5,"right",GREY)
        self.text(x+w+.9,y+.55,vmax,5.5,color=GREY)


def minimal_axis(ax):
    for loc in ["top","right"]:
        ax.spines[loc].set_visible(False)
    ax.tick_params(axis="both", which="major", direction="out", length=1.5,
                   pad=1.1, labelsize=5.5)
    ax.minorticks_off()


def render_planes(s,coords):
    examples=pd.read_csv(DATA/"trace_summary.csv")
    neighbours=pd.read_csv(DATA/"ranked_neighbours.csv")
    case=examples.iloc[0]
    counts=examples.set_index(["method","direction","seed"])
    assert [int(counts.loc[(F,d,1),"true_pair_rank"]) for d in DIRECTIONS]==[12,340]
    assert (counts.loc[(F,DIRECTIONS[0],1),"query_cell_id"]==counts.loc[(F,DIRECTIONS[1],1),"query_cell_id"])
    s.text(1.8,4.2,"b",11.1,bold=True)
    s.text(7.2,4.15,"Retrieval of the paired profile from the same nucleus",9.4,bold=True)
    s.text(177.8,4.4,"5,049 paired nuclei",6.8,"right",GREY)
    s.line(1.8,7.9,178,7.9)
    for d,x in zip(DIRECTIONS,[7.3,100.5]):
        planes.plane_view(s,coords,case,neighbours,counts,d,x,rank_format="Partner rank {rank} of {n}")
    s.line(2,62.3,7,62.3,planes.TEAL,.9)
    s.text(8,62.3,"Top 15 neighbours",6.2)
    s.line(36,62.3,41,62.3,planes.ROSE,.95,"--")
    s.points(38.5,62.3,s=9,marker="D",facecolors="white",edgecolors=planes.ROSE,linewidths=.65,zorder=6)
    s.text(42,62.3,"Measured partner",6.2)
    s.text(178,62.3,"Naive CD20+ B cell  ·  donor 6  ·  input PCs 1–2",6.2,"right",planes.MUTED)
    return case.query_cell_id


def load_data():
    nuc=pd.read_csv(DATA/"nuclei.csv.gz",
        usecols=["method","seed","donor","cell_id","direction","true_pair_rank","top15"])
    selected=nuc[nuc.method.isin([F,C]) & nuc.seed.eq(1)].copy()
    assert len(selected)==5049*2*2
    query=selected[selected.method.eq(F) & selected.direction.eq(DIRECTIONS[0])]
    indexed=query.set_index("cell_id").sort_index()
    donor=indexed.donor
    donor_weight=1/(10*donor.groupby(donor).transform("size").to_numpy())
    ranks={}
    for (m,d),rows in selected.groupby(["method","direction"]):
        r=rows.set_index("cell_id").loc[indexed.index,"true_pair_rank"].to_numpy()
        ranks[m,d]=r
    coords=pd.read_csv(DATA/"pc_views.csv.gz")
    pc={d:coords[coords.assay.eq(d.split("_to_")[0])].set_index("cell_id").loc[indexed.index,["PC1","PC2"]].to_numpy() for d in DIRECTIONS}
    mat=np.vstack(list(pc.values()))
    extrema=mat.min(0),mat.max(0)
    return ranks,donor,donor_weight,coords,pc,[extrema[0][0],extrema[1][0],extrema[0][1],extrema[1][1]]


def local_maps(s,ranks,pc,extent):
    s.text(3,15.4,"a   Top-15 partner recall mapped onto input PCs",7.8,bold=True)
    info=[]
    for j,(d,x) in enumerate(zip(DIRECTIONS,[12.2,48.6])):
        s.text(x+13.7,22.0,d.replace("_to_"," → "),6.7,"center",bold=True)
        a=(ranks[F,d]<=15).astype(float)
        c=(ranks[C,d]<=15).astype(float)
        opts=dict(gridsize=21,extent=extent,mincnt=3,linewidths=.11,edgecolors="face")
        coord=pc[d]
        for row, (y, metric, cmap, lim) in enumerate([
                (25.0,100*a,SEQ,(0,100)), (55.9,100*(a-c),DIV,(-100,100))]):
            ax=s.axes(x,y,27.4,20.6)
            hexbins=ax.hexbin(coord[:,0],coord[:,1], C=metric, reduce_C_function=np.mean,
                              cmap=cmap,vmin=lim[0],vmax=lim[1],**opts)
            ax.set(xlim=extent[:2],ylim=extent[2:])
            ax.set_xticks([-10,20],labels=[] if row==0 else ["−10","20"])
            ax.set_yticks([-10,10],labels=["−10","10"] if j==0 else [])
            minimal_axis(ax)
            if row==0:
                centres=hexbins.get_offsets()
                n=ax.hexbin(coord[:,0],coord[:,1], C=np.ones(len(a)), reduce_C_function=np.sum,**opts)
                assert np.array_equal(centres,n.get_offsets())
                n_bin=n.get_array().astype(int)
                n.remove()
                assert n_bin.min()>=3
                local=pd.DataFrame({"direction":d,"PC1":centres[:,0],"PC2":centres[:,1],
                                    "n_nuclei":n_bin,"scMACA_top15_percent":hexbins.get_array()})
            else:
                assert np.array_equal(centres,hexbins.get_offsets())
                local["scMACA_minus_Seurat_pp"]=hexbins.get_array()
        info.append(local)
    s.scale(14,49.1,15,SEQ,"0","100")
    s.text(40,49.6,"scMACA recall (%)",6.15)
    s.scale(14,83.2,15,DIV,"−100","+100")
    s.text(40,83.7,"scMACA − Seurat CCA (pp)",6.15)
    s.text(45,89,"Input PC1 (x), PC2 (y)",6.1,"center",GREY)
    return pd.concat(info,ignore_index=True)


def ribbons(ax,table):
    palette=["#20857B","#BC8A55","#B8C7C8"]
    gap=5
    r=100*table
    left=np.r_[0,np.cumsum(r.sum(1))[:-1]+gap*np.arange(1,3)]
    right=np.r_[0,np.cumsum(r.sum(0))[:-1]+gap*np.arange(1,3)]
    starts_l,starts_r=left.copy(),right.copy()
    for i in range(3):
        for j in range(3):
            h=r[i,j]
            a,b=left[i],right[j]
            verts=[(.08,a),(.50,a),(.50,b),(.92,b),(.92,b+h),(.50,b+h),(.50,a+h),(.08,a+h),(.08,a)]
            ax.add_patch(PathPatch(MplPath(verts,[1,4,4,4,2,4,4,4,79]),
                                     facecolor=palette[j],edgecolor="white",lw=.14,alpha=.88))
            left[i]+=h
            right[j]+=h
    for x,starts,sizes in [(0.07,starts_l,r.sum(1)),(.93,starts_r,r.sum(0))]:
        for i,(y,h) in enumerate(zip(starts,sizes)):
            ax.plot([x,x],[y,y+h],c=palette[i],lw=1.65,solid_capstyle="butt")
    ax.set(xlim=(0,1),ylim=(110,0))
    ax.set_axis_off()


def reciprocal(s,supp,ranks,weights):
    s.text(2.2,70.4,"Partner rank in both directions",7.75,bold=True)
    supp.text(89,15.4,"b   Joint RNA and ATAC partner ranks",7.8,bold=True)
    bins=np.r_[np.arange(.5,16,1.),np.unique(np.round(np.geomspace(18,520,15)))+.5]
    densities={m:np.histogram2d(ranks[m,DIRECTIONS[0]],ranks[m,DIRECTIONS[1]],bins=(bins,bins))[0] for m in (F,C)}
    v_max=max(z.max() for z in densities.values())
    info=[]
    for j,(m,x) in enumerate(zip((F,C),(10.8,49.0))):
        s.text(x+12.5,76.5,METHOD_NAME[m],6.8,"center",bold=True)
        ax=s.axes(x,80.1,25,22.0)
        z=densities[m].T
        assert z.sum()==5049
        ax.pcolormesh(bins,bins,np.ma.masked_equal(z,0),cmap=SEQ,
                      norm=LogNorm(vmin=1,vmax=v_max),shading="flat",linewidth=0)
        ax.axvline(15.5,color="#A66932",lw=.65,ls="--")
        ax.axhline(15.5,color="#A66932",lw=.65,ls="--")
        ax.set(xscale="log",yscale="log",xlim=(.5,520.5),ylim=(.5,520.5))
        ax.set_xticks([1,15,500],["1","15","500"])
        ax.set_yticks([1,15,500],["1","15","500"])
        if j == 0:
            ax.set_ylabel("ATAC → RNA rank", fontsize=5.8, labelpad=.8)
        minimal_axis(ax)
        rna,atac=(np.digitize(ranks[m,d],[16,51]) for d in DIRECTIONS)
        matrix=np.zeros((3,3))
        for i in range(3):
            for k in range(3):
                mask=(rna==i)&(atac==k)
                matrix[i,k]=weights[mask].sum()
                info.append(dict(method=m,RNA_band=["1–15","16–50","51+"][i],
                                 ATAC_band=["1–15","16–50","51+"][k],n_nuclei=int(mask.sum()),
                                 donor_weighted_percent=100*matrix[i,k]))
        assert np.isclose(matrix.sum(),1)
        s.text(x+12.5,111.8,f"{100*matrix[0,0]:.2f}%",6.75,"center",COLOURS[m],True)
        rx=99+41*j
        supp.text(rx+11,22.0,METHOD_NAME[m],6.7,"center",bold=True)
        ribbons(supp.axes(rx,25.4,23,13.3),matrix)
        supp.text(rx,41.1,"RNA",5.9,color=GREY)
        supp.text(rx+23,41.1,"ATAC",5.9,"right",GREY)
    for x,label,color in [(96.7,"1–15","#20857B"),(119.8,"16–50","#BC8A55"),(147.5,"51+","#B8C7C8")]:
        supp.rect(x,44.3,2,1.6,color)
        supp.text(x+3,45,label,5.95)
    s.text(42.4,107.2,"RNA → ATAC rank",5.9,"center",GREY)
    s.text(42.4,116.4,"Top 15 in both directions · equal donor weights",6.1,"center",GREY)
    s.scale(62.7,70.0,10,SEQ,"1",str(int(v_max)))
    s.text(67.7,73.1,"Nuclei / bin (log)",5.45,"center",GREY)
    return pd.DataFrame(info),int(v_max)


def tails(s,supp,ranks,donor,weights):
    s.text(92,70.4,"Partner recall by search depth",7.75,bold=True)
    supp.text(89,52.7,"c   Ranks of partners outside the top 15",7.8,bold=True)
    k=np.arange(1,51)
    curves=[]
    summaries=[]
    for j,(d,x) in enumerate(zip(DIRECTIONS,[101.7,144.0])):
        s.text(x+14.0,76.5,d.replace("_to_"," → "),6.8,"center",bold=True)
        ax=s.axes(x,80.1,28.3,22.0)
        sx=98.0+42.0*j
        supp.text(sx+12.1,59.4,d.replace("_to_"," → "),6.7,"center",bold=True)
        lower=supp.axes(sx,62.6,25.8,14.4)
        for m,i in [(F,0),(C,1)]:
            r=ranks[m,d]
            per_donor=[]
            for dn in sorted(donor.unique()):
                dd=r[donor.to_numpy()==dn]
                y=(dd[:,None]<=k[None,:]).mean(0)*100
                per_donor.append(y)
                curves.extend(dict(direction=d,method=m,donor=dn,k=int(kk),percent_recovered=float(tt))
                              for kk,tt in zip(k,y))
            ds=np.asarray(per_donor)
            ax.fill_between(k,ds.min(0),ds.max(0),alpha=.17,color=COLOURS[m],linewidth=0)
            style="-" if m==F else "--"
            marker="o" if m==F else "D"
            ax.plot(k,ds.mean(0),color=COLOURS[m],lw=1.06,ls=style)
            ax.scatter(15,ds.mean(0)[14],color=COLOURS[m],edgecolors="white",linewidths=.35,s=10,marker=marker,zorder=4)
            failed=r>15
            values=r[failed]
            ww=weights[failed]
            idx=np.argsort(values)
            qq=np.interp([.1,.25,.5,.75,.9],np.cumsum(ww[idx])/ww.sum(),values[idx])
            edges=np.geomspace(15.5,513,19)
            hv,_=np.histogram(values,bins=edges,weights=ww)
            ridge=.67*hv/hv.max()
            lower.stairs(i-ridge,edges,baseline=i,fill=True,color=COLOURS[m],alpha=.28,lw=0)
            lower.plot([qq[0],qq[4]],[i]*2,color=COLOURS[m],lw=.62)
            lower.plot([qq[1],qq[3]],[i]*2,color=COLOURS[m],lw=1.90,solid_capstyle="butt")
            lower.scatter(qq[2],i,facecolor="white",edgecolor=COLOURS[m],lw=.63,s=9,marker=marker,zorder=5)
            summaries.append(dict(method=m,direction=d,missed=int(failed.sum()),
                        median_rank=qq[2],Q1=qq[1],Q3=qq[3],P10=qq[0],P90=qq[4],
                        top15_percent_equal_donor=ds.mean(0)[14]))
        ax.axvline(15,color=GREY,ls=":",lw=.54,zorder=0)
        ax.set(xlim=(1,50), ylim=(0,85),xticks=[1,15,50])
        ax.set_yticks([0,40,80],["0","40","80"])
        if j==0: ax.set_ylabel("Recall (%)",fontsize=5.95,labelpad=1)
        minimal_axis(ax)
        lower.set(xlim=(15.5,513),xscale="log",ylim=(1.27,-.77))
        lower.set_xticks([16,100,500],["16","100","500"])
        lower.set_yticks([])
        minimal_axis(lower)
        lower.spines["left"].set_visible(False)
    s.text(137.6,107.2,"Neighbours searched",6.0,"center",GREY)
    for sheet,yy in [(s,114.4),(supp,88.4)]:
        for x,m in [(106.5,F),(140.4,C)]:
            sheet.line(x,yy,x+5,yy,COLOURS[m],1,"-" if m==F else "--")
            sheet.points(x+2.5,yy,s=7,marker="o" if m==F else "D",facecolors="white",
                     edgecolors=COLOURS[m],linewidths=.55,zorder=6)
            sheet.text(x+6.0,yy,METHOD_NAME[m],6.05)
    supp.text(132.4,82.8,"Rank of missed partner",6.1,"center",GREY)
    return pd.DataFrame(curves),pd.DataFrame(summaries)


def render(out):
    out.mkdir(exist_ok=True,parents=True)
    ranks,donor,weights,coords,pc,extent=load_data()
    s=Sheet()
    case=render_planes(s,coords)
    s.line(1.8,66.3,178,66.3)
    s.line(89.4,68.7,89.4,117.3)
    supp=Sheet(119)
    supp.text(2.0,4.3,"Supplementary Figure 22. Within-donor ranks of true RNA–ATAC partners in marrow nuclei",8.9,bold=True)
    supp.text(2.0,9.8,"5,049 paired nuclei  ·  10 donors  ·  seed 1",6.5,color=GREY)
    supp.line(2,12.2,178,12.2)
    supp.line(85,14.5,85,90.7)
    supp.line(88.9,49.2,178,49.2)
    local=local_maps(supp,ranks,pc,extent)
    bands,max_count=reciprocal(s,supp,ranks,weights)
    curves,summary=tails(s,supp,ranks,donor,weights)
    plt.close(supp.fig)
    s.fig.savefig(out/"panel_b.pdf",metadata={"CreationDate":None,"ModDate":None})
    plt.close(s.fig)
