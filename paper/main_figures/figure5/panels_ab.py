"""Measured protein distributions and RNA preprocessing controls for Figure 5a–b."""
from pathlib import Path
import sys

import numpy as np
from matplotlib.lines import Line2D

from inputs import Measurements, Data, CASES, COL, MK
from style import INK, LIGHT, MUTED, PLUM, TEAL, plt


def text_at(fig, x, y, value, *, size=6.15, **style):
    """Position a label in millimetres from the upper left."""
    w, h = fig.get_size_inches() * 25.4
    fig.text(x / w, 1 - y / h, value, fontsize=size, color=style.pop("color", INK),
             va="center", **style)


def axes_at(fig, x, y, w, h):
    width, height = fig.get_size_inches() * 25.4
    ax = fig.add_axes([x / width, 1 - (y + h) / height, w / width, h / height])
    ax.tick_params(length=1.65, pad=1.45, labelsize=5.8)
    ax.spines[["top", "right"]].set_visible(False)
    return ax


def header(height, letter, title):
    fig = plt.figure(figsize=(180 / 25.4, height / 25.4), facecolor="white")
    text_at(fig, 2, 3.5, letter, size=10.2, weight="bold")
    text_at(fig, 8, 3.5, title, size=8.6, weight="bold")
    fig.add_artist(Line2D([2/180, 178/180], [1 - 7.1/height]*2,
                          lw=.55, color=LIGHT, transform=fig.transFigure))
    return fig


def draw_a():
    data = Measurements()
    height = 53
    fig = header(height, "a", "T-cell stimulation increases surface CD25 in all ten donors")
    for x, color, marker, label in [(116, TEAL, "o", "Unstimulated"), (142, PLUM, "^", "Stimulated (48 h)")]:
        fig.add_artist(Line2D([x/180], [1-3.5/height], transform=fig.transFigure,
                              marker=marker, ms=3.6, mec=color, mfc=color, ls="none"))
        text_at(fig, x + 2.2, 3.5, label, size=6.2, color=color)
    for slot, i in enumerate(np.argsort(data.delta, kind="stable")):
        row, col = divmod(slot, 5)
        x, y = 12.0 + 33.4*col, 12.7 + 18.0*row
        text_at(fig, x, y - 2.5, f"Donor {data.donors[i]}", size=6.3, weight="bold")
        text_at(fig, x + 17.0, y - 2.5, f"Δ +{data.delta[i]:.2f}", size=5.95, color=MUTED)
        ax = axes_at(fig, x, y, 28.3, 12.6)
        for j, (color, marker) in enumerate([(TEAL, "o"), (PLUM, "^")]):
            values = data.hist[i, j]
            ax.stairs(values, data.edges, fill=True, fc=color, alpha=.19, lw=0)
            ax.stairs(values, data.edges, color=color, lw=.8)
            avg = data.m[i, j]
            ax.plot([avg, avg], [0, 70], color=color, lw=.52, ls=(0, (1.6, 1.5)), zorder=3)
            ax.scatter([avg], [70], marker=marker, s=9, c=color, lw=.23,
                       edgecolor="white", zorder=4)
        ax.set(xlim=(0, 5), ylim=(0, 76), xticks=[0, 2, 4], yticks=[0, 70])
        ax.tick_params(axis="y", labelleft=col == 0, left=col == 0)
        ax.tick_params(axis="x", bottom=row == 1, labelbottom=row == 1)
    text_at(fig, 2.4, 28.1, "Cells per bin (%)", rotation=90, ha="center")
    text_at(fig, 90, 50.7, "Normalized surface CD25", ha="center")
    text_at(fig, 177.5, 50.7, "Δ  stimulated − unstimulated mean", ha="right", color=MUTED, size=6)
    return fig


def preprocessing_plot(ax, data, case, *, bias, show_y):
    k = CASES.index(case)
    if bias:
        values = data.control[:, k], data.stim[:, k]
        limits, ticks = (-1.65, 1.65), [-1, 0, 1]
        ax.axhline(0, lw=.43, color="#A3B1AE", ls=":")
        ax.axvline(0, lw=.43, color="#A3B1AE", ls=":")
    else:
        values = data.obs, data.pred[:, k]
        limits, ticks = (0, 3.12), [0, 1.5, 3]
    ax.plot(limits, limits, color=MUTED, lw=.6, ls=(0, (3, 2)), zorder=1)
    ax.scatter(*values, marker=MK[k], s=13, color=COL[k], edgecolors="white",
               linewidths=.28, zorder=3)
    ax.set(xlim=limits, ylim=limits, xticks=ticks, yticks=ticks)
    if not bias:
        ax.set_xticklabels(["0", "1.5", "3"])
        ax.set_yticklabels(["0", "1.5", "3"])
    ax.tick_params(axis="y", labelleft=show_y, left=show_y)
    ax.set_title(case, fontsize=6.5, weight="bold", color=COL[k], pad=2)


def draw_b():
    data = Data()
    fig = header(46, "b", "RNA centring and scaling alter CD25 induction estimates")
    text_at(fig, 178, 3.5, "Gene mean / SD     G  pooled     C  capture", ha="right", size=6.25)
    text_at(fig, 12, 10.8, "Recovery of measured induction", size=7.25, weight="bold")
    text_at(fig, 121, 10.8, "Bias in each culture", size=7.25, weight="bold")
    for col, case in enumerate(CASES):
        ax = axes_at(fig, 12.5 + 24.5*col, 17, 21, 20)
        preprocessing_plot(ax, data, case, bias=False, show_y=col == 0)
    for col, case in enumerate(("GG", "CC")):
        ax = axes_at(fig, 122 + 29*col, 17, 21, 20)
        preprocessing_plot(ax, data, case, bias=True, show_y=col == 0)
    text_at(fig, 2.1, 27.2, "Estimated induction", ha="center", rotation=90)
    text_at(fig, 59.5, 43.3, "Measured induction", ha="center")
    text_at(fig, 112.0, 27.2, "Stimulated bias", ha="center", rotation=90)
    text_at(fig, 147.0, 43.3, "Unstimulated bias", ha="center")
    return fig
