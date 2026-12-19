"""Figure 5d. Donor-level bias and reference-culture sensitivity in the native workflow."""
from pathlib import Path
import sys

from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np

from inputs import COLOURS, NAMES, SEEDS, donor_induction as load
from style import INK, LIGHT, MUTED


def draw_d():
    width, height = 180, 61
    data = load()
    measured = data["induction_observed"][0, 0, 0]
    errors = data["induction_predicted"] - data["induction_observed"]
    absolute = np.abs(errors).mean(axis=3)
    np.testing.assert_allclose(errors, data["bias"], atol=2e-10)
    np.testing.assert_allclose(np.abs(errors), data["response_MAE"], atol=2e-10)
    fig = plt.figure(figsize=(width/25.4, height/25.4), facecolor="white")

    def label(x, y, text, size=6.2, **kwargs):
        return fig.text(x/width, 1-y/height, text, fontsize=size, va="center", **kwargs)

    def axis(x, w):
        a = fig.add_axes([x/width, 16.0/height, w/width, 29.5/height])
        a.tick_params(pad=1.25, length=2, labelsize=5.9)
        return a

    label(2, 3.4, "d", 10.2, weight="bold")
    label(8, 3.4, "CD25 induction error by donor and reference culture", 8.6, weight="bold")
    fig.add_artist(Line2D([.011, .989], [1-6.7/height]*2, color=LIGHT, lw=.55,
                          transform=fig.transFigure))
    label(9.0, 9.4, "Donor induction bias", 7.3, weight="bold")
    label(42.2, 9.4, "Both cultures, seed 1", 6.05, color=MUTED)
    label(86.5, 9.4, "Absolute induction error across ten donors", 7.3, weight="bold")
    marks = ("s", "^", "D", "o")
    donor40 = np.flatnonzero(data["ids"]==40).item()
    for m in (2, 3):
        name, colour, marker = NAMES[m], COLOURS[m], marks[m]
        x, w = 11.8+33.0*(m-2), 26.8
        a = axis(x, w)
        a.set(xlim=(1.04,3.05), ylim=(-.69,.89), xticks=[1.5,2.0,2.5,3], yticks=[-.5,0,.5])
        a.axhline(0, color=MUTED, lw=.65, ls=(0,(2.5,2.0)), zorder=0)
        a.axhline(errors[0,0,m].mean(), color=colour, lw=.95, alpha=.85, zorder=1)
        a.scatter(measured, errors[0,0,m], s=13, marker=marker, facecolor=colour,
                  edgecolor="white", linewidth=.36, zorder=3)
        a.annotate("40",(measured[donor40],errors[0,0,m,donor40]),xytext=(7.8,8.0),
                   textcoords="offset points", color=INK, size=6.0, ha="center",va="center",
                   bbox=dict(boxstyle="square,pad=0.04",fc="none",ec="none"),
                   arrowprops=dict(arrowstyle="-",color=MUTED,lw=.5,shrinkA=.3,shrinkB=2.7))
        a.set_yticklabels(["−0.5","0","+0.5"] if m==2 else [])
        if m==2:
            a.set_ylabel("Estimated − measured", fontsize=6.0, labelpad=1.1)
        else:
            a.tick_params(axis="y", left=True, labelleft=False)
        label(x+w/2, 13.0, name if m==3 else "scMACA centroid", 6.55,
              ha="center", weight="bold", color=colour)
    label(42, 52.1, "Measured CD25 induction", 6.45, ha="center")

    for s, seed in enumerate(SEEDS):
        x, w = 91.3+44.1*s, 38.4
        a = axis(x, w)
        a.set(xlim=(-.17,1.17), ylim=(.16,.68), xticks=[0,1], xticklabels=["Both","Matched"],
              yticks=[.2,.4,.6])
        a.set_axisbelow(True)
        a.grid(axis="y", color=LIGHT, lw=.45)
        for m, (colour, marker) in enumerate(zip(COLOURS, marks)):
            a.plot([0,1], absolute[:,s,m], lw=1.35 if m==3 else .85, color=colour,
                   marker=marker, markersize=3.5, markerfacecolor=colour,
                   markeredgecolor="white", markeredgewidth=.35, zorder=3)
        if s==0:
            a.set_ylabel("Mean absolute error", fontsize=6.05, labelpad=1.2)
        else:
            a.tick_params(axis="y", left=True, labelleft=True)
        label(x+w/2, 13, f"Seed {seed}", 6.4, weight="bold", ha="center")
    label(132.4, 52.1, "Eligible reference cultures", 6.45, ha="center")
    label(7.0, 57.4, "Solid line, mean bias. Donor 40 is shown in c.", 6.0, color=MUTED)
    for x,name,colour,marker in zip((88.4,113.8,135.0,156.4),NAMES,COLOURS,marks):
        fig.add_artist(Line2D([x/width],[1-57.4/height],transform=fig.transFigure,
                              color=colour,marker=marker,markersize=3.4,ls="none"))
        label(x+1.85,57.4,name,6.05)
    return fig
