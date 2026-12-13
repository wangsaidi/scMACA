"""Draw the cohort-wide protein comparison underneath the approved Figure 3b PC maps."""

from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgba
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WIDTH, HEIGHT = 180, 57
INK = "#213B40"
SUB = "#48636A"
RULE = "#CDDAD8"
SCMACA = "#087C7B"
BATCH = "#A65F38"
METHODS = ["scmaca_original_raw_full", "batchmean"]


def load():
    cells = pd.read_csv(HERE / "data/B_marker_cells.csv.gz")
    keys = ["seed", "query_assay", "pool", "query_index"]
    assert not cells.duplicated(keys + ["method"]).any()
    full = cells[cells.method == METHODS[0]].set_index(keys).sort_index()
    centroid = cells[cells.method == "scmaca_original_raw_centroid"].set_index(keys).sort_index()
    for col in ("measured_CD19", "measured_CD20", "predicted_CD19", "predicted_CD20", "joint_error"):
        np.testing.assert_allclose(full[col], centroid[col], atol=1e-9, rtol=0)
    for pool, fn in (("all", "B_marker_all_references.csv"), ("B","B_marker_B_references.csv")):
        frozen = pd.read_csv(HERE / "data" / fn).dropna(subset=["seed"]).set_index(["method","seed","query_assay"])
        current = cells[cells.pool == pool].groupby(["method","seed","query_assay"]).joint_error.mean()
        np.testing.assert_allclose(current.reindex(frozen.index),frozen.D,atol=1e-8,rtol=0)
    return cells[cells.method.isin(METHODS)].pivot(index=keys, columns="method", values="joint_error")


def draw(out):
    scores = load()
    focal = pd.read_csv(HERE / "data/B_query_summary.csv").set_index("query_assay").query_index
    style = {"font.family":"DejaVu Sans", "font.size":5.2, "pdf.fonttype":42, "svg.fonttype":"none",
             "svg.hashsalt":"fig3-cohort-protein", "axes.linewidth":.45, "text.color":INK,
             "axes.labelcolor":SUB, "xtick.color":SUB, "ytick.color":SUB}
    with plt.rc_context(style):
        fig=plt.figure(figsize=(WIDTH/25.4,HEIGHT/25.4))
        def txt(x,y,s,size=5.2,color=SUB,bold=False,ha="left"):
            fig.text(x/WIDTH,1-y/HEIGHT,s,ha=ha,va="center",fontsize=size,color=color,
                     fontweight="bold" if bold else "normal")
        def ln(x,y,x2,y2):
            fig.add_artist(plt.Line2D([x/WIDTH,x2/WIDTH],[1-y/HEIGHT,1-y2/HEIGHT],
                transform=fig.transFigure,linewidth=.45,color=RULE))
        txt(3,3, "CD19/CD20 error in B cells (percentile points)",6.4,INK,True)
        txt(77,3,"Full = centroid = scMACA input PCs",5.1,SCMACA)
        txt(177.5,3,"Dots, seed 1     Means, seeds 1 / 18",5.2,ha="right")
        ln(3,5.2,177.5,5.2)
        for direction_id,(assay,other,n) in enumerate([("RNA","ATAC",263),("ATAC","RNA",355)]):
            left=3+direction_id*90
            txt(left,8.1,f"{assay} → {other}",6.0,INK,True)
            txt(left+25,8.1,f"{n} B cells",5.4)
            ln(left,10.3,left+84.5,10.3)
            for group_id,(pool,pool_name) in enumerate([("all","All reference cells"),("B","B references only")]):
                start=left+group_id*42.7
                centre=start+22.3
                txt(centre,13.2,pool_name,5.65,INK,True,"center")
                side=24.1
                ax=fig.add_axes([(centre-side/2)/WIDTH,1-(16.2+side)/HEIGHT,side/WIDTH,side/HEIGHT])
                xmethod,ymethod=METHODS
                points=scores.xs((1,assay,pool),level=("seed","query_assay","pool"))
                second=scores.xs((18,assay,pool),level=("seed","query_assay","pool"))
                assert len(points)==n and np.array_equal(points.index,second.index)
                assert points.to_numpy().max() < 125
                x,y=points[xmethod],points[ymethod]
                ax.plot([0,125],[0,125],ls=(0,(2,2)),lw=.52,color="#6D827F",zorder=1)
                colors=[to_rgba(SCMACA if a<b else BATCH if a>b else SUB,.48) for a,b in zip(x,y)]
                ax.scatter(x,y,s=3.25,c=colors,linewidths=0,zorder=2)
                example=points.loc[focal.loc[assay]]
                ax.scatter(example[xmethod],example[ymethod],marker="s",s=13.8,facecolors="none",edgecolors=INK,lw=.65,zorder=3)
                ax.set(xlim=(-2,125),ylim=(-2,125),xticks=(0,60,120),yticks=(0,60,120),
                       xlabel="scMACA error",ylabel="Batch-mean error" if group_id==0 else "")
                ax.set_aspect("equal",adjustable="box")
                for k in ("right","top"): ax.spines[k].set_visible(False)
                for k in ("left","bottom"): ax.spines[k].set_color("#95AAA3")
                ax.tick_params(labelsize=5.05,length=1.7,width=.45,pad=1)
                ax.xaxis.label.set_size(5.1);ax.yaxis.label.set_size(5.1);ax.xaxis.labelpad=.9;ax.yaxis.labelpad=1.15
                if pool == "B":
                    assert not ((x<65) & (y>68)).any()
                    ax.add_patch(Rectangle((0,0),15,15,fill=False,edgecolor="#765A76",lw=.5,zorder=4))
                    zoom=ax.inset_axes([.065,.58,.37,.37])
                    zoom.set(xlim=(-.4,15.4),ylim=(-.4,15.4),xticks=[],yticks=[])
                    for spine in zoom.spines.values():
                        spine.set_linewidth(.42)
                        spine.set_color("#765A76")
                    zoom.plot([0,15],[0,15],ls=(0,(2,2)),lw=.45,color="#6D827F")
                    zoom.scatter(x,y,s=1.6,c=colors,linewidths=0,zorder=2)
                    if max(example[xmethod],example[ymethod])<=15:
                        zoom.scatter(example[xmethod],example[ymethod],marker="s",s=7.0,facecolor="none",edgecolor=INK,lw=.4,zorder=3)
                    ax.text(.065,.555,"0–15 zoom",transform=ax.transAxes,ha="left",va="top",fontsize=5.05,color="#765A76")
                for y0,col,method,lab in [(50.2,SCMACA,xmethod,"scMACA"),(54.4,BATCH,ymethod,"Batch mean")]:
                    txt(start+2.8,y0,lab,5.35,col)
                    txt(start+39.9,y0,f"{points[method].mean():.2f} / {second[method].mean():.2f}",5.45,col,True,"right")
        for extension in ("pdf","svg"):
            meta={"Title":"Protein prediction errors across all B-cell queries"}
            meta.update({"CreationDate":None,"ModDate":None} if extension=="pdf" else {"Date":None})
            fig.savefig(out / f"Protein_comparison.{extension}",metadata=meta)
        plt.close(fig)
