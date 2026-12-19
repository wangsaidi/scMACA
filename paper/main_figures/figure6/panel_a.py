"""Human Immune group means and matched-cell shifts from the frozen RNA fits."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D

from style import INK, LIGHT, MUTED, PLUM, TEAL, ax, label, plt
from inputs import immune as load


def draw_a():
    data = load()
    width, height = 180, 58
    fig = plt.figure(figsize=(width/25.4, height/25.4), facecolor="white")
    colours = (TEAL, PLUM)
    markers = ("o", "^")
    names = ("Plasma cells", "Monocyte-derived DCs")
    label(fig, 2, 3.6, "a", 10.3, weight="bold")
    label(fig, 8, 3.6, "Batch mixing by immune cell type across Harmony fits", 8.6, weight="bold")
    for x, name, mark, colour in zip((104.5, 136), names, markers, colours):
        fig.add_artist(Line2D([x/width], [1-3.6/height], transform=fig.transFigure,
                              marker=mark, ms=4, color=colour, ls="none"))
        label(fig, x+2, 3.6, name, 6.3, color=colour)
    fig.add_artist(Line2D([2/width, 178/width], [1-7.3/height]*2,
                          color=LIGHT, lw=.6, transform=fig.transFigure))

    label(fig, 2, 11, "Human Immune input", 7.15, weight="bold")
    location = ax(fig, 11.4, 20.2, 28.7, 21.7)
    location.scatter(*data.pc.T, s=.4, color="#C1CCC9", lw=0, rasterized=True)
    for j in (1, 0):
        f = data.f[j, "A"]
        location.scatter(f.pc1, f.pc2, s=(2.4, 2.0)[j], c=colours[j],
                         marker=markers[j], lw=0, alpha=.76, rasterized=True)
    location.set(xlabel="Input PC1", ylabel="PC2", xticks=[0, 200, 400], yticks=[-100, 0, 50])
    location.set_xlim(-38, 423); location.set_ylim(-145, 96)
    location.set_ylabel("PC2", labelpad=.4)
    label(fig, 24.5, 53.7, "33,506 cells", 6.2, ha="center", color=MUTED)

    label(fig, 47, 11, "Mean mixing change by annotation", 7.15, weight="bold")
    label(fig, 126.8, 11, "Grey, other annotations", 5.75, ha="right", color=MUTED)
    xstarts = (52.0, 78.7, 105.4)
    conditions = ("10-source fit", "Same fit", "9-source refit")
    populations = ("All cells", "Shared cells", "Shared cells")
    axis_bounds = (-.100, .148)
    for k, (x, cond, pop) in enumerate(zip(xstarts, conditions, populations)):
        a = ax(fig, x, 21.1, 21.4, 21.4)
        labx = x+10.7
        label(fig, labx, 15, cond, 6.15, weight="bold", ha="center")
        label(fig, labx, 18.1, pop, 5.95, color=MUTED, ha="center")
        a.plot(axis_bounds, axis_bounds, color=MUTED, lw=.55, ls=(0,(2,2)), zorder=1)
        a.axhline(0,color="#C4D2CF",lw=.5,zorder=0)
        a.axvline(0,color="#C4D2CF",lw=.5,zorder=0)
        xs,ys=data.all[:,:,k]
        a.scatter(xs,ys,s=8,c="#ACB9B8",lw=0,zorder=2)
        for j,idx in enumerate(data.idx):
            a.scatter(xs[idx],ys[idx],s=21,marker=markers[j],color=colours[j],
                      edgecolor="white",lw=.38,zorder=4)
        a.set(xlim=axis_bounds,ylim=axis_bounds,xticks=[-.08,0,.10],yticks=[-.08,0,.10])
        a.tick_params(labelleft=True, labelsize=5.45, pad=1.15)
        if k==0: a.set_ylabel("Seed 18",fontsize=6.2,labelpad=1.2)
        # The colours and glyphs refer to the same two populations as the header.
        for j,dx in [(0,-7),(1,2)]:
            raw=data.f[j,"ABC"[k]]
            fig.add_artist(Line2D([(labx+dx)/width],[1-54.1/height],transform=fig.transFigure,
                                  marker=markers[j],ms=2.8,c=colours[j],ls="none"))
            label(fig,labx+dx+1.55,54.1,f"{len(raw):,}",5.95,c=colours[j])
    label(fig, 89.5, 49.0, "Seed 1 · Harmony − input PCA", 6.2, ha="center")

    label(fig, 156.8, 11, "Change in DC mixing contrast", 7.15, weight="bold", ha="center")
    _, shared, refit = [data.f[1,k] for k in "ABC"]
    assert shared.index.equals(refit.index)
    coords = shared[["pc1","pc2"]].to_numpy()
    shift = (refit.e1 - shared.e1).to_numpy()
    # Use a single scale for both signs, rounded outwards to 0.01.
    limit = np.ceil(np.max(np.abs(shift)) * 100) / 100
    norm = Normalize(vmin=-limit, vmax=limit)
    cmap=LinearSegmentedColormap.from_list("refit_shift", ["#325E97","#EEF0E9","#AB4E2F"])
    data_min=coords.min(axis=0)
    data_max=coords.max(axis=0)
    pad=.055*(data_max-data_min)
    xlim=(data_min[0]-pad[0],data_max[0]+pad[0])
    ylim=(data_min[1]-pad[1],data_max[1]+pad[1])
    label(fig,156.8,15, f"{len(shift)} shared DCs", 6.15,ha="center",color=MUTED)
    a=ax(fig,142.8,17.9,28.0,19.9)
    pts=a.scatter(*coords.T,c=shift,s=3.4,marker=markers[1],cmap=cmap,norm=norm,
                  edgecolor="#5A6666",lw=.10)
    a.set(xlim=xlim,ylim=ylim,aspect="equal",xticks=[-15,0,10],yticks=[-5,5,15])
    a.tick_params(pad=1.1,length=1.35,labelsize=5.4)
    a.set_ylabel("PC2",fontsize=5.8,labelpad=.55)
    label(fig,157.5,41.1,"Input PC1",6.05,ha="center")
    label(fig,157.5,45.0,"Mixing shift · 9-source − 10-source",6.0,ha="center")
    scale=ax(fig,143.5,47.4,28,1.65)
    bar=fig.colorbar(pts,cax=scale,orientation="horizontal",
                     ticks=[norm.vmin,0,norm.vmax])
    bar.set_ticklabels([f"−{abs(norm.vmin):.2f}","0",f"+{norm.vmax:.2f}"])
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=5.55,pad=1.0,length=1.4)
    label(fig,156.8,55.5,"Restriction shift = 0 in retained DCs",5.8,ha="center",color=MUTED)
    return fig
