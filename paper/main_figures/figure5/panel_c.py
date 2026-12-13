"""Selected C20 retrievals, C02 reference CD25, and a cohort readout from C07."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon

from inputs import ARM, ARM_COL as COL, SYMBOL, axis, label, trace as load
from style import INK, LIGHT, MUTED, sheet


def _project(xy, elevation):
    return np.column_stack((.15 + .63*xy[:, 0] + .17*xy[:, 1],
                            elevation + .07*xy[:, 0] + .23*xy[:, 1]))


def _retrieval(fig, data, uv, culture, left):
    q = data.q[culture]
    ids = data.references[culture]
    color = COL[culture]
    label(fig, left+24, 14.0, f"{ARM[culture]} T cell", 7.05, c=color, bold=True, ha="center")
    ax = axis(fig, left, 15.9, 49, 24.7)
    ax.set(xlim=(0, 1.01), ylim=(0, 1.0))
    ax.axis("off")
    corners = np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    for elevation, show in ((.66, data.donor==40), (.035, data.donor!=40)):
        ax.add_patch(Polygon(_project(corners, elevation), fc="#F0F5F2", ec="#B5C9C1", lw=.65))
        xy = _project(uv[show], elevation)
        ax.scatter(*xy.T, s=.35, color="#BFCFC8", lw=0, rasterized=True)
    center = _project(uv[[q]], .66)[0]
    ends = _project(uv[ids], .035)
    paths = np.stack((np.repeat(center[None, :], len(ids), axis=0), ends), axis=1)
    ax.add_collection(LineCollection(paths, linewidths=.42, colors=[COL[a] for a in data.arm[ids]], alpha=.58))
    for group, mark in enumerate(SYMBOL):
        subset = data.arm[ids]==group
        if subset.any():
            ax.scatter(*ends[subset].T, s=7.5, marker=mark, c=COL[group], ec="white", lw=.26, zorder=4)
    ax.scatter(*center, marker="D", s=18, facecolor="white", edgecolor=INK, linewidth=.85, zorder=5)
    if culture==0:
        ax.text(.155, .81, "Query", ha="right", color=MUTED, fontsize=6)
        ax.text(.155, .145, "Refs", ha="right", color=MUTED, fontsize=6)
    label(fig,left+25.4,42.1,f"{int(data.arm[ids].sum())}/{len(ids)} stimulated references",6.25,c=color,ha="center")

    # Sorting and deterministic vertical displacement are display operations only.
    ix = ids[np.argsort(data.y[ids],kind="stable")]
    strip = axis(fig,left+6.4,45.0,39.9,5.6)
    jitter = .26*np.sin(np.arange(len(ix))*2.39996)
    for group, symbol in enumerate(SYMBOL):
        take = data.arm[ix]==group
        if take.any():
            strip.scatter(data.y[ix][take],jitter[take],s=7.5,color=COL[group],marker=symbol,lw=.22,ec="white",zorder=2)
    strip.axvline(data.y[q],color=INK,linestyle=":",lw=1.0)
    strip.axvline(data.transfer[culture],color=INK,lw=1.0)
    strip.set(xlim=(-.09,4.14),ylim=(-.43,.43),xticks=[0,2,4],yticks=[])
    strip.spines["left"].set_visible(False)
    strip.tick_params(axis="x",pad=1,length=2,labelsize=6.05)
    label(fig,left+25.5,55.9,"Reference surface CD25",6.1,ha="center")
    label(fig,left+25.5,60.5,f"Measured {data.y[q]:.2f}   ·   transferred {data.transfer[culture]:.2f}",
          6.15,ha="center")


def draw_c():
    data=load()
    fig=sheet(64,"c","Estimating CD25 from RNA neighbours in other donors",
              "Full scMACA in donor 40 (left)   ·   Four RNA representations across all 9,737 T cells (right)")
    uv=(data.pc-data.pc.min(axis=0))/np.ptp(data.pc,axis=0)
    for arm,left in enumerate((.8,51.3)):
        _retrieval(fig,data,uv,arm,left)
    fig.add_artist(Line2D([103/180]*2,[.045,.81],transform=fig.transFigure,color=LIGHT,lw=.55))
    label(fig,106.1,13.4,"Queries with only same-culture neighbours",7.05,bold=True)
    values=data.pure_by_donor
    row_names=["Pooled PCA","Input PCs","Centroid","Full scMACA"]
    for arm,x in enumerate((128,155)):
        ax=axis(fig,x,20.6,22.4,27.5)
        col=COL[arm]
        label(fig,x+11.2,17.8,ARM[arm],6.6,c=col,ha="center",bold=True)
        for j,vals in enumerate(values[:,arm]):
            ax.axhline(j,c=LIGHT,lw=.44,zorder=0)
            offsets=.15*np.sin(np.arange(len(vals))*2.39996)
            ax.scatter(vals,j+offsets,s=6.4,marker=SYMBOL[arm],facecolor="white",edgecolor=col,linewidth=.45)
            ax.scatter(vals.mean(),j,s=17,marker=SYMBOL[arm],facecolor=col,edgecolor=INK,linewidth=.4,zorder=5)
        ax.set(ylim=(3.55,-.55),xlim=(-4.8,104.8),yticks=[],xticks=[0,50,100])
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="x",pad=1,length=2,labelsize=6.05)
        if arm==0:
            for j,name in enumerate(row_names):
                ax.text(-.10,j,name,ha="right",va="center",transform=ax.get_yaxis_transform(),fontsize=6.25,
                        weight="bold" if j==3 else "normal",color=INK)
    label(fig,151.8,54.1,"Fraction of query cells (%)",6.3,ha="center")
    label(fig,141.9,60.5,"Open, donor   ·   Filled, ten-donor mean",6.15,c=MUTED,ha="center")
    return fig
