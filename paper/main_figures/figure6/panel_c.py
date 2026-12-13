"""Trace four observed scMACA queries and show the paired counts for their cohorts."""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
import numpy as np

from inputs import DS, NAMES, archives as load
from style import INK, LIGHT, MUTED, TEAL, ax, label

WIDTH, HEIGHT = 180, 82
OTHER = "#A65D3F"
SHADE = LinearSegmentedColormap.from_list("cell_counts", ["#AECAC1", "#6A998A", "#315D5B", "#133C43"])
NORM = LogNorm(vmin=1, vmax=2000)


def project(uv, offset):
    """Preserve C20's local display coordinates in both planes."""
    return np.column_stack((.03 + .72 * uv[:, 0] + .19 * uv[:, 1],
                            offset + .05 * uv[:, 0] + .20 * uv[:, 1]))


def draw_c():
    data = load()
    fig = plt.figure(figsize=(WIDTH/25.4, HEIGHT/25.4), facecolor="white")
    label(fig, 2, 3.6, "c", 10.25, weight="bold")
    label(fig, 8, 3.6, "Rescoring archived scMACA coordinates changes cell neighbours", 8.6, weight="bold")
    label(fig, 178, 3.6, "30 neighbours per cell", 6.4, ha="right", color=MUTED)
    fig.add_artist(Line2D([2/WIDTH, 178/WIDTH], [1-7.3/HEIGHT]*2,
                          transform=fig.transFigure, color=LIGHT, lw=.6))

    for j, sample in enumerate(data):
        q = sample.q
        centre = 23 + 44.5*j
        dataset_title = "Simulation" if sample.ds == "data2" else NAMES[j]
        label(fig, centre, 10.65, dataset_title, 6.95, weight="bold", ha="center")
        transform = "50D → 10 PCs" if sample.ds != DS[-1] else "2D UMAP · standardized only"
        label(fig, centre, 13.95, transform, 6.0, ha="center", color=MUTED)
        query_label = "Type 3" if sample.ds == "data2" and sample.labels[q] == "type3" else str(sample.labels[q])
        label(fig, centre, 17.25, query_label, 6.3, ha="center", weight="bold")

        # Frame the union of both real neighbour sets exactly as in C20.
        focus = np.unique(np.r_[q, sample.native[q], sample.rescored[q]])
        lo, hi = sample.display[focus].min(axis=0), sample.display[focus].max(axis=0)
        span = np.maximum((hi-lo)*1.25, np.ptp(sample.display, axis=0)*.06)
        uv = (sample.display - (lo+hi)/2)/span + .5
        inside = ((uv >= 0) & (uv <= 1)).all(axis=1)
        assert inside[focus].all()
        plane = ax(fig, centre-20.5, 18.95, 41, 18.75)
        plane.set(xlim=(-.025, 1.0), ylim=(.04, .92))
        plane.set_axis_off()
        corners = np.array([[0,0], [1,0], [1,1], [0,1]])
        origins = []
        for idx, offset in zip(sample.idx, (.64, .08)):
            xy = project(uv, offset)
            plane.add_patch(Polygon(project(corners, offset), closed=True, facecolor="#F2F6F4",
                                    edgecolor="#B4C8C0", linewidth=.54))
            plane.scatter(*xy[inside].T, s=.43, color="#CFDBD5", linewidths=0)
            refs = idx[q]
            same = sample.labels[refs] == sample.labels[q]
            for keep, color, marker in [(~same, OTHER, "^"), (same, TEAL, "o")]:
                if keep.any():
                    plane.scatter(*xy[refs[keep]].T, s=8.6, c=color, marker=marker,
                                  linewidths=.28, edgecolors="white", zorder=4)
            origins.append(xy[q])
            plane.scatter(*xy[q], s=17.5, facecolor="white", edgecolor=INK, marker="D",
                          linewidth=.85, zorder=5)
        plane.plot(*np.asarray(origins).T, color=MUTED, ls=":", lw=.57)

        ranks = ax(fig, centre-15.6, 38.15, 31.2, 3.2)
        ranks.set(xlim=(-.65,29.65), ylim=(-.46,1.46))
        ranks.set_axis_off()
        for k, hits in enumerate(sample.matches):
            ranks.scatter(np.arange(30), np.full(30,1-k), s=4.5, marker="s", lw=0,
                          c=np.where(hits[q], TEAL, OTHER))
        old, new = sample.count[:,q]
        label(fig, centre, 43.8, f"{old} → {new} matches   ·   {sample.ret[q]} IDs kept",
              6.05, ha="center")

        tile = ax(fig, centre-10.4, 54.7, 20.8, 20.8)
        edges = np.arange(-.5, 31, 1)
        hist = np.histogram2d(*sample.count, bins=(edges, edges))[0].T
        assert int(hist.sum()) == 2000
        tile.pcolormesh(edges, edges, np.ma.masked_equal(hist, 0), cmap=SHADE, norm=NORM,
                        edgecolors="none", shading="flat")
        tile.plot([0,30], [0,30], ls=(0,(1.8,2.2)), c="#7E9390", lw=.55, zorder=3)
        tile.scatter(*sample.count.mean(axis=1), s=18, fc="none", ec="#FFF", marker="D",
                     lw=1.65, zorder=4)
        tile.scatter(*sample.count.mean(axis=1), s=18, fc="none", ec=OTHER, marker="D",
                     lw=.85, zorder=5)
        tile.set(xlim=(-1.4,31.4), ylim=(-1.4,31.4), xticks=[0,15,30], yticks=[0,15,30])
        tile.tick_params(pad=1.15, length=1.7, labelsize=5.65)
        if j == 0:
            tile.set_ylabel("Rescored matches", fontsize=6.0, labelpad=1.3)
        else:
            tile.tick_params(labelleft=False)

    label(fig, 3, 47.5, "Upper: archived   ·   Lower: rescored", 6.05)
    label(fig, 61, 47.5, "◇ query", 6.05)
    label(fig, 77, 47.5, "● same label", 6.05, color=TEAL)
    label(fig, 98.5, 47.5, "▲ other label", 6.05, color=OTHER)
    label(fig, 177, 47.5, "Strips order neighbours by distance", 6.0, ha="right", color=MUTED)

    label(fig, 3, 51.7, "2,000 matched queries per dataset", 6.6, weight="bold")
    label(fig, 52, 51.7, "◇ cohort mean", 6.0, color=OTHER)
    label(fig, 103, 51.7, "Cells per tile", 6.0)
    for i, count in enumerate((1, 10, 100, 1000)):
        x = 126.8 + 12.3*i
        label(fig, x, 51.7, "■", 7.15, color=SHADE(NORM(count)))
        label(fig, x+2.8, 51.7, f"{count:,}", 5.8, color=MUTED)
    label(fig, 90, 80.5, "Archived same-label neighbours (of 30)", 6.1, ha="center")
    return fig
