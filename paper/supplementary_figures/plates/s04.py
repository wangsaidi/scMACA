"""Measured Vallet CD25 and a paired Lawlor protein control for Figure 5."""
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parents[1]
DATA = HERE / "data"
INK, TEAL, RUST, BLUE, GREY = "#19323b", "#087f80", "#b65428", "#37779a", "#91a3a7"
CASES = ["GG", "CG", "GC", "CC"]
MODES = ["scmaca_original_full", "scmaca_original_centroid", "scmaca_shared_pca",
         "pca_global", "pca_perbatch", "batchmean", "clusterMNN_native", "fastMNN_r",
         "harmony_direct_python", "scanorama", "scvi_shared"]
LABELS = ["Full\nscMACA", "Centroid\nscMACA", "Shared-input\nPCA", "Global\nPCA",
          "Per-batch\nPCA", "Batch\ncentring", "ClusterMNN", "fastMNN", "Harmony", "Scanorama", "scVI"]


def panel(fig, x, y, letter, title):
    fig.text(x, y, letter, va="center", weight="bold", color=INK, fontsize=11)
    fig.text(x+.032, y, title, va="center", weight="bold", color=INK, fontsize=8.1)


def axis(fig, box):
    ax = fig.add_axes(box)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_linewidth(.45)
    ax.spines[["left","bottom"]].set_color(GREY)
    ax.tick_params(labelsize=6.3, length=2, width=.45, pad=2, colors=INK)
    return ax


def key(ax, specs, **kwargs):
    hs=[Line2D([],[],linestyle="none",marker=m,markersize=4.0,color=c,
               markerfacecolor=f,markeredgewidth=.8,label=s) for m,c,f,s in specs]
    return ax.legend(handles=hs, fontsize=6.1,frameon=False, handletextpad=.3,
                     columnspacing=.9,borderpad=0,borderaxespad=0,**kwargs)


def build(fig):
    v=pd.read_csv(DATA/"s04_vallet.csv")
    q=pd.read_csv(DATA/"s04_lawlor_query.csv").iloc[0]
    refs=pd.read_csv(DATA/"s04_reference_cells.csv")
    g=pd.read_csv(DATA/"s04_lawlor_donors.csv")
    data=pd.read_csv(DATA/"s04_lawlor_methods.csv")
    # Match Fig. 5a in both panels. The measurements are shared across PC choices.
    assert v.groupby("donor")[["measured_N","measured_D","measured_induction"]].nunique().eq(1).all().all()
    assert np.allclose(v.measured_induction,v.measured_D-v.measured_N)
    assert np.allclose(v.vehicle_bias,v.predicted_N-v.measured_N)
    assert np.allclose(v.stimulated_bias,v.predicted_D-v.measured_D)
    assert np.allclose(v.signed_bias,v.stimulated_bias-v.vehicle_bias)
    vv=v.query("case=='GG'").sort_values(["measured_induction","donor"]).set_index("donor")
    donors=vv.index
    panel(fig,.027,.907,"a","Measured CD25 in paired cultures")
    panel(fig,.467,.907,"b","Culture and induction bias from RNA PCs")
    ax=axis(fig,[.102,.64,.302,.213])
    y=np.arange(10)
    ax.hlines(y,vv.measured_N,vv.measured_D,color="#bdcaca",lw=.85)
    for col,c,marker in [("measured_N",TEAL,"o"),("measured_D",RUST,"^")]:
        ax.scatter(vv[col], y, s=14,c=c,marker=marker,zorder=3)
    ax.set(yticks=y, yticklabels=donors, ylim=(9.6,-.6), xlim=(0,3.5),xticks=[0,1,2,3])
    ax.set_xlabel("Mean surface CD25 (normalised ADT)",fontsize=6.7)
    ax.set_ylabel("Vallet donor",fontsize=6.7)
    key(ax,[("o",TEAL,TEAL,"Unstimulated"),("^",RUST,RUST,"Stimulated (48 h)")],
        loc="lower left",bbox_to_anchor=(0,1.025),ncol=2)
    cm=LinearSegmentedColormap.from_list("protein_bias",[BLUE,"#ffffff",RUST])
    bias=np.column_stack([v.pivot(index="donor",columns="case",values=k).loc[donors,case]
                          for case in CASES for k in ["vehicle_bias","stimulated_bias","signed_bias"]])
    ax=fig.add_axes([.553,.64,.385,.213])
    assert np.abs(bias).max()<1.7
    im=ax.imshow(bias,aspect="auto",interpolation="nearest",cmap=cm,vmin=-1.7,vmax=1.7)
    for split in [2.5,5.5,8.5]:
        ax.axvline(split,color="white",lw=2)
    ax.set(yticks=y,yticklabels=donors,xticks=range(12),xticklabels=["U","S","Δ"]*4)
    ax.tick_params(axis="both",labelsize=6.2,length=0,pad=2)
    for sp in ax.spines.values():sp.set_visible(False)
    for idx,case in enumerate(CASES):
        ax.text((idx+.5)/4,1.04,case,transform=ax.transAxes,ha="center",fontsize=6.8,weight="bold")
    cb=fig.colorbar(im,cax=fig.add_axes([.60,.591,.167,.009]),orientation="horizontal",ticks=[-1.7,0,1.7])
    cb.ax.tick_params(labelsize=6,length=2,pad=1);cb.outline.set_visible(False)
    fig.text(.782,.595,"Predicted − measured CD25",va="center",fontsize=6.4,color=INK)
    fig.text(.102,.565,"Donors ordered by increasing CD25 induction",fontsize=6.2,color=INK)
    fig.text(.553,.565,"U, unstimulated    S, stimulated    Δ, induction (S − U)",fontsize=6.2,color=INK)
    fig.text(.553,.548,"Gene mean / SD     G, pooled cells    C, donor–culture capture",fontsize=6.2,color=INK)
    panel(fig,.027,.510,"c","Protein transfer to one Lawlor naïve CD4 T cell")
    panel(fig,.478,.510,"d","Refinement effects across Lawlor donors")
    full_box=axis(fig,[.068,.308,.16,.142])
    for group,mark,col,face in [("centroid_only","s",RUST,"none"),("full_only","o",TEAL,"none"),("shared","D",INK,INK)]:
        pts=refs[refs.membership.eq(group)]
        full_box.scatter(pts.CD25,pts.CD69,marker=mark,s=12 if group!="shared" else 17,
                         facecolor=face,edgecolor=col,lw=.7,zorder=3)
    full_box.set(xlim=(-.16,4.60),ylim=(0,4.9),aspect="equal",xticks=[0,2,4],yticks=[0,2,4])
    full_box.set_ylabel("CD69 (normalised ADT)",fontsize=6.3)
    full_box.add_patch(Rectangle((1,2.65),.87,1.03,fill=False,ec="#5f7175",lw=.7,ls="--"))
    full_box.set_title("Neighbour proteins",fontsize=6.7,weight="bold",pad=3)
    ax=axis(fig,[.2755,.308,.139,.142])
    p=np.array([[q[f"{mode}_CD25"], q[f"{mode}_CD69"]] for mode in ["measured","centroid","full"]])
    handles=[("*",INK,INK,"Query"),("s",RUST,RUST,"Centroid"),("o",TEAL,TEAL,"Full")]
    for i,mode in enumerate(("centroid","full"),1):
        neighbours=refs[refs.membership.isin([mode+"_only","shared"])]
        assert len(neighbours)==30 and np.allclose(neighbours[["CD25","CD69"]].mean(),p[i])
    for i,(marker,c,fc,label) in enumerate(handles):
        if i: ax.plot(p[[0,i],0],p[[0,i],1],color=c,lw=1.05,zorder=2)
        ax.scatter(*p[i],marker=marker,color=fc,edgecolors=c,s=42 if i==0 else 24,lw=.9,zorder=3)
    ax.set(xlim=(1.0,1.87),ylim=(2.65,3.68),xticks=[1.0,1.4,1.8],yticks=[2.8,3.2,3.6],aspect="equal")
    ax.set_title("Query and predictions",fontsize=6.7,weight="bold",pad=3)
    fig.text(.069,.480,"Donor 07  ·  run 1  ·  seed 1",fontsize=6.2,color=INK)
    fig.text(.237,.278,"CD25 (normalised ADT)",ha="center",fontsize=6.3,color=INK)
    for i,offset in [(1,(-8,3)),(2,(8,4))]:
        mid=(p[i]+p[0])/2
        ax.annotate(f"{np.linalg.norm(p[i]-p[0]):.3f}",xy=mid,xytext=offset,
                    textcoords="offset points",fontsize=6.3,color=[RUST,TEAL][i-1],ha="center")
    ref_key=[("s",RUST,"none","Centroid"),("o",TEAL,"none","Full"),("D",INK,INK,"Shared")]
    for centre,specs in [(.138,ref_key),(.351,handles)]:
        fig.legend(handles=[Line2D([],[],ls="",marker=mk,ms=4 if mk=="*" else 3.4,mec=clr,mfc=fc,label=term)
                            for mk,clr,fc,term in specs],
                   loc="center",bbox_to_anchor=(centre,.257),ncols=3,frameon=False,
                   fontsize=6,handlelength=.8,handletextpad=.25,columnspacing=.65)
    assert np.allclose(g.gap,g.reassigned-g.matched)
    for j,(measure,title) in enumerate([("matched","Paired error"),("gap","Pairing gap")]):
        ax=axis(fig,[.555+j*.216,.295,.170,.153])
        tbl=g.pivot(index="donor",columns=["mode","seed"],values=measure)
        vals=tbl["full"]-tbl["centroid"]
        y=np.arange(len(vals))
        ax.axhspan(5.50,6.50,color="#e8f1ef",zorder=0)
        ax.axvline(0,color="#819499",ls=":",lw=.7,zorder=1)
        ax.hlines(y,vals[1],vals[18],color="#a8b9bc",lw=.7,zorder=2)
        for seed,m,fc in [(1,"o",INK),(18,"D","white")]:
            ax.scatter(vals[seed],y,s=12,marker=m,facecolor=fc,edgecolor=INK,lw=.65,zorder=3)
        ax.set(xlim=(-.075,.143),ylim=(9.62,-.62),
               yticks=y,yticklabels=[i.rsplit("_",1)[1] for i in vals.index],
               xticks=[-.06,0,.06,.12])
        ax.set_title(title,fontsize=6.8,weight="bold",pad=3)
        ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
        if j:ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Lawlor donor",fontsize=6.5)
            ax.get_yticklabels()[6].set_weight("bold")
    fig.text(.555,.480,"Both plots show full − centroid (normalised ADT)",fontsize=6.4,color=INK)
    fig.legend(handles=[Line2D([],[],ls="none",marker=m,mfc=fc,mec=INK,ms=3.5,label=f"Seed {s}")
                       for s,m,fc in [(1,"o",INK),(18,"D","white")]],loc="center right",
               bbox_to_anchor=(.95,.269),ncols=2,frameon=False,fontsize=6.1,handlelength=.8,handletextpad=.3,columnspacing=1)
    panel(fig,.027,.223,"e","Joint protein error in 4,575 stimulated T cells")
    ax=axis(fig,[.096,.118,.862,.078])
    ax.axvspan(-.46,1.46,color="#eaf4f2",zorder=0)
    for i,mode in enumerate(MODES):
        z=data[data.method==mode].set_index("seed").loc[[1,18],"D"]
        c=[TEAL,RUST][i] if i<2 else "#536e77"
        ax.plot([i-.11,i+.11],z,color=c,lw=.8)
        for x,value,m,fc in zip([i-.11,i+.11],z,["o","D"],[c,"white"]):
            ax.scatter(x,value,marker=m,s=13,color=fc,edgecolors=c,lw=.75,zorder=3)
    ax.set(xlim=(-.5,10.5),ylim=(.78,.96),yticks=[.80,.85,.90,.95],xticks=range(11),xticklabels=LABELS)
    ax.tick_params(axis="x",labelsize=6.0)
    ax.set_ylabel("Mean joint error\n(normalised ADT)",fontsize=6.5)
    fig.text(.96,.223,"Lower is better",va="center",ha="right",fontsize=6.3,color=INK)
    key(ax,[("o",INK,INK,"Seed 1"),("D",INK,"white","Seed 18")],loc="upper left",ncol=2,bbox_to_anchor=(.20,1.0))
    counts=pd.read_csv(DATA/"s04_cell_outcomes.csv")
    strip=fig.add_axes([.24,.032,.718,.021])
    left=0
    for row,color in zip(counts.itertuples(),["#beded8","#e8e6df","#edd0be"]):
        strip.barh(0,row.cells,left=left,color=color,edgecolor="white",lw=.8,height=1)
        strip.text(left+row.cells/2,0,f"{row.full_minus_centroid} · {row.cells:,}",fontsize=6.1,ha="center",va="center",color=INK)
        left+=row.cells
    strip.set(xlim=(0,left),ylim=(-.5,.5))
    strip.set_axis_off()
    fig.text(.028,.043,"Full vs centroid\nSingle-cell error",fontsize=6.2,va="center",color=INK)
