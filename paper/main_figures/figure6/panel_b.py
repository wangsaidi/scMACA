"""Figure 6b: paired plasma-cell scores by source and a close-up of sign changes."""
from pathlib import Path
import sys


from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from style import INK, LIGHT, MUTED, ax, label, np, plt
from inputs import LIM, QCOL, QMARK, SLAB, SOURCES, dataset


def draw_b():
    x, y, u, v, q, r, src, _ = dataset()
    height = 55.0
    fig = plt.figure(figsize=(180/25.4, height/25.4), facecolor="white")
    label(fig, 2, 3.6, "b", 10.4, weight="bold")
    label(fig, 8, 3.6, "The mean plasma-cell mixing contrast reverses across Harmony fits", 8.6, weight="bold")
    label(fig, 178, 3.6, f"Mean at seed 1: {x.mean():+.3f} → {y.mean():+.3f}".replace("-", "−"),
          6.4, color=MUTED, ha="right")
    fig.add_artist(Line2D([2/180,178/180],[1-7.3/height]*2, transform=fig.transFigure, color=LIGHT, lw=.55))

    label(fig, 11, 10.8, "Plasma cells by recorded source", 7.1, weight="bold")
    label(fig, 65, 10.8, "Harmony − input PCA · seed 1", 6.1, color=MUTED)
    # Pad the same seed-1 window in the four boxes and inset to show whole markers.
    bounds = (-.0375, .0375, -.095, .095)
    side = 26.0
    for j, source in enumerate(SOURCES):
        left = 11.5+j*31.5
        a = ax(fig, left, 17.9, side, side)
        take = src==source
        for i in np.flatnonzero(take):
            k = q[i]
            dot = a.scatter(x[i], y[i], s=11, color=QCOL[k], marker=QMARK[k],
                            edgecolor="white", linewidth=.28, zorder=3)
            dot.set_gid(f"plasma_id_{i+1:03d}")
        a.axhline(0, color="#8D9D9B", lw=.5)
        a.axvline(0, color="#8D9D9B", lw=.5)
        a.add_patch(Rectangle((bounds[0], bounds[2]), bounds[1]-bounds[0], bounds[3]-bounds[2],
                              fill=False, ec=INK, lw=.6, ls=(0,(2.4,1.4)), zorder=5))
        a.set(xlim=(-LIM,LIM), ylim=(-LIM,LIM), xticks=[-.3,0,.3], yticks=[-.3,0,.3],
              aspect="equal")
        a.tick_params(labelsize=5.8, length=1.65, pad=1)
        a.tick_params(axis="y", labelleft=True, left=True)
        label(fig, left+side/2, 15.1, f"{SLAB[j]} ({take.sum()})", 6.45, ha="center", weight="bold")
    label(fig, 2.0, 30.9, "Nine-source fit", 6.25, ha="center", rotation=90)
    label(fig, 71.75, 49.5, "Ten-source fit", 6.35, ha="center")

    centre = 159.2
    label(fig, centre, 10.8, "Near zero across seeds", 7.1, ha="center", weight="bold")
    zoom = ax(fig, centre-14.8, 17.9, 29.6, side)
    switch = q!=r
    near = (x>=bounds[0]) & (x<=bounds[1]) & (y>=bounds[2]) & (y<=bounds[3])
    assert np.array_equal(near, (np.abs(x)<=.035) & (np.abs(y)<=.09))
    assert switch.sum()==3 and (near[switch]).all()
    assert ((u[switch]>=bounds[0]) & (u[switch]<=bounds[1]) &
            (v[switch]>=bounds[2]) & (v[switch]<=bounds[3])).all()
    zoom.scatter(x[near & ~switch], y[near & ~switch], c="#ACB9B8", s=7, linewidth=0, zorder=2)
    zoom.axhline(0, color="#8D9D9B", lw=.5)
    zoom.axvline(0, color="#8D9D9B", lw=.65)
    for i in np.flatnonzero(switch):
        zoom.plot([x[i],u[i]], [y[i],v[i]], color=INK, lw=.8, zorder=4)
        zoom.scatter(x[i],y[i],marker="o",s=13,c=QCOL[q[i]], edgecolor=INK,linewidth=.45,zorder=5)
        zoom.scatter(u[i],v[i],marker="o",s=13,facecolor="white",edgecolor=QCOL[r[i]],linewidth=.9,zorder=5)
    zoom.set(xlim=bounds[:2], ylim=bounds[2:], xticks=[-.03,0,.03], yticks=[-.08,0,.08],
             xticklabels=["−0.03","0","0.03"], yticklabels=["−0.08","0","0.08"])
    zoom.tick_params(pad=1, length=1.4, labelsize=5.8)
    label(fig, centre, 15.1, f"{switch.sum()} cells change quadrant", 6.45, ha="center")
    label(fig, centre, 49.5, "● Seed 1    ○ Seed 18", 6.1, ha="center")
    upper_left = q == 0
    upper_left_repeat = r == 0
    assert upper_left.sum() == upper_left_repeat.sum()
    shared = np.count_nonzero(upper_left & upper_left_repeat)
    label(fig, 71.75, 53.6,
          f"Ten-source − / nine-source +     {upper_left.sum()}/{len(q)} at each seed · {shared} shared IDs",
          6.1, ha="center", color=MUTED)
    return fig
