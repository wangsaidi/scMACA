"""Compact Hao vaccine-study plate."""
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize


OUT = Path(__file__).resolve().parents[1]
DATA = OUT / "data"
INK, TEAL, ORANGE, BLUE, PURPLE = "#19323b", "#087f80", "#b65428", "#37779a", "#78558b"
GRAY, LINE = "#657881", "#c4cdd0"


def axis(fig, box):
    a = fig.add_axes(box)
    a.spines[["top","right"]].set_visible(False)
    for side in ["bottom","left"]:
        a.spines[side].set(color="#83969b", linewidth=.55)
    a.tick_params(length=2.25, width=.5, pad=2, colors=INK, labelsize=6.3)
    return a


def heading(fig, x, y, letter, title):
    fig.text(x, y, letter, fontsize=11, weight="bold", va="center", color=INK)
    fig.text(x+.032, y, title, fontsize=8.25, weight="bold", va="center", color=INK)


def handle(color, lab, marker="o", hollow=False):
    return Line2D([], [], linestyle="", marker=marker, mfc="white" if hollow else color,
                  mec=color, mew=.8, ms=4.1, label=lab)


def key(fig, x, y, handles, cols=1):
    fig.legend(handles=handles, bbox_to_anchor=(x,y), loc="upper left", frameon=False,
               borderaxespad=0, handlelength=1.1, columnspacing=1, handletextpad=.32,
               fontsize=6.15, ncol=cols)


def build(fig):
    probes, donors, pool, hold = [pd.read_csv(DATA / f"s06_{name}.csv") for name in
                                  ("probes","donors","pools","heldout")]
    heading(fig,.028,.904,"a","Day-7 protein responses across vaccine-study batches")
    key(fig,.100,.880,[handle(GRAY,"Other probes",hollow=True),handle(ORANGE,"CD25","^"),handle(TEAL,"CD69","s")],3)
    scale = .006
    transform = lambda x: np.arcsinh(np.asarray(x)/scale)
    ticks = [-.04,0,.04,.2]
    ticklabels = ["−0.04","0","0.04","0.20"]
    limits = transform([-.095,.32])
    assert np.allclose(probes.training_minus_matched_B,-probes.B)
    assert np.allclose(probes.training_minus_matched_C,-probes.C)
    for i, (batch, rows) in enumerate(probes.groupby("setting", sort=True)):
        ax = axis(fig, [.108 + i*.282,.690,.220,.141])
        ax.set(xlim=limits, ylim=limits)
        ax.plot(limits, limits, color=LINE, lw=.55, ls=":", zorder=0)
        ax.axvline(0,lw=.55,color="#89999c"); ax.axhline(0,lw=.55,color="#89999c")
        other=rows[rows.named_marker.isna()]
        ax.scatter(transform(other.training_minus_matched_B), transform(other.training_minus_matched_C), s=5.5,
                   edgecolors="#719198",facecolors="none",linewidths=.42,alpha=.82)
        for name, color, mark in [("CD25",ORANGE,"^"),("CD69",TEAL,"s")]:
            focal = rows.loc[rows.named_marker.eq(name)]
            ax.scatter(transform(focal.training_minus_matched_B),transform(focal.training_minus_matched_C),s=24,color=color,
                       marker=mark,edgecolor="white",linewidth=.45,zorder=5)
        ax.set_xticks(transform(ticks), ticklabels)
        ax.set_yticks(transform(ticks), ticklabels if i==0 else [])
        ax.set_title(f"Batch {i+1}   ·   P{1+i*4}–P{4+i*4}",fontsize=7.1,color=INK,loc="left",pad=2.5)
        if i==0: ax.set_ylabel("Within-lane contrast (C)",fontsize=6.8)
    fig.text(.36,.655,"Across-lane contrast (B)",ha="center",fontsize=6.8,color=INK)
    fig.text(.36,.634,"Training-mean error − RNA error (training SD)    Positive favours RNA",ha="center",fontsize=6.2,color=GRAY)
    # Each probe contributes once. Both batches use the same panel, with different donors.
    categories=np.select([(probes.training_minus_matched_B>0)&(probes.training_minus_matched_C>0),
                          probes.training_minus_matched_B>0,probes.training_minus_matched_C>0],[0,1,2],default=3)
    matched=probes.assign(preference=categories).pivot(index="probe",columns="setting",values="preference")
    matrix=pd.crosstab(matched.Batch1,matched.Batch2).reindex(index=range(4),columns=range(4),fill_value=0)
    assert matrix.sum().sum()==224 and matrix.loc[0,0]==110
    ax=fig.add_axes([.738,.689,.202,.145])
    cmap=LinearSegmentedColormap.from_list("vaccine_equal",["#f1f5f4","#77b5ad","#075e65"])
    ax.pcolormesh(np.arange(5)-.5,np.arange(5)-.5,matrix,cmap=cmap,vmin=0,vmax=matrix.values.max(),linewidth=0)
    ax.invert_yaxis()
    labs=["Both","B","C","None"]
    ax.set(xticks=range(4),yticks=range(4),xticklabels=labs,yticklabels=labs)
    ax.tick_params(length=0,pad=2,labelsize=6.2)
    for row in range(4):
        for col in range(4):
            value=matrix.iat[row,col]
            ax.text(col,row,str(value),ha="center",va="center",fontsize=6.5,
                    color="white" if value>=70 else INK)
    for spine in ax.spines.values():spine.set_visible(False)
    ax.set_title("RNA favoured under B or C",fontsize=7.0,weight="bold",pad=4)
    ax.set_ylabel("Batch 1",fontsize=6.4,labelpad=2)
    ax.set_xlabel("Batch 2",fontsize=6.4,labelpad=2)
    fig.text(.844,.634,"224 matched antibody probes",ha="center",fontsize=6.2,color=GRAY)

    heading(fig,.028,.593,"b","Lane mixing and rule B error relative to PCA")
    key(fig,.53,.570,[handle(GRAY,"Seed 1"),handle(GRAY,"Seed 18",hollow=True)],2)
    key(fig,.12,.570,[handle(TEAL,"Lane-mean centring"),handle(ORANGE,"Harmony")],2)
    for k,(column,xpos,label) in enumerate([("delta_mixing",.121,"Change in lane entropy (×1,000)"),
                                            ("delta_B",.561,"Change in B error (training SD ×1,000)")]):
        ax=axis(fig,[xpos,.369,.345,.157])
        ax.axvline(0,color="#95a6aa",ls="--",lw=.65)
        ax.axhline(3.5,color=LINE,lw=.55,ls=":")
        for (donor,method), pair in donors.groupby(["donor","method"]):
            pair=pair.sort_values("seed")
            offset, col= (-.14,TEAL) if method=="lane_mean_center" else (.14,ORANGE)
            row=int(donor[1:])-1+offset
            vals=pair[column].to_numpy()*1000
            ax.plot(vals,[row,row],color=col,lw=.85)
            for j,val in enumerate(vals):
                ax.scatter(val,row,s=11,marker="o",edgecolor=col,facecolor=col if j==0 else "white",lw=.7,zorder=4)
        ax.set(ylim=(7.6,-.6), xlabel=label)
        ax.xaxis.label.set_size(6.7)
        ax.set_yticks(range(8), [f"P{i}" for i in range(1,9)])
        ax.spines["left"].set_visible(False); ax.tick_params(axis="y",length=0)

    heading(fig,.028,.287,"c","Donor omission in batch 2 (rule B)")
    heading(fig,.492,.287,"d","Held-out CD25/CD69 by donor")
    ax=axis(fig,[.125,.112,.330,.139])
    ax.axvline(0,color=LINE,lw=.8)
    columns=[("full_pool",GRAY,"o"),("reduced_pool",TEAL,"s"),("refit",ORANGE,"^")]
    for row,rec in pool.query("batch=='Batch2' and rule=='B'").iterrows():
        y=int(rec.omitted[1:])-5 + (-.155 if rec.seed==1 else .155)
        # The refit and scoring_only fields already use the displayed ×1,000 scale.
        assert np.isclose(rec.full_pool*1000, rec.scoring_only)
        vals=[rec.full_pool*1000,rec.reduced_pool*1000,rec.refit]
        ax.plot([min(vals),max(vals)],[y,y],color=LINE,lw=.65,zorder=1)
        for value,(_,color,marker) in zip(vals,columns):
            ax.scatter(value,y,marker=marker,s=13,facecolor=color if rec.seed==1 else "white",edgecolor=color,linewidth=.65,zorder=3)
    ax.set_yticks(range(4),["P5","P6","P7","P8"]); ax.set(ylim=(3.55,-.55), xlabel="Harmony − PCA error (training SD ×1,000)")
    ax.xaxis.label.set_size(6.6);ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0)
    key(fig,.075,.279,[handle(GRAY,"Scoring only"),handle(TEAL,"Scoring + pool","s"),handle(ORANGE,"Full refit","^")],3)
    # Separate a discovery disagreement and the measured held-out error on the same donor.
    hold=hold.sort_values("donor")
    codemap=LinearSegmentedColormap.from_list("error_shift",["#087f80","#f6f6f2","#aa4d25"])
    for j,target in enumerate(["B","C"]):
        ax=fig.add_axes([.564+j*.146,.103,.123,.139])
        values=np.stack([(hold[m+target]-hold["test_RNA_"+target]).to_numpy()
                       for m in ["policy_B_test_","policy_C_test_","test_training_"]],axis=1)
        grid=np.vstack([values,values.mean(axis=0)])
        assert np.max(np.abs(grid))<.08
        im=ax.pcolormesh(np.arange(4)-.5,np.arange(10)-.5,grid,cmap=codemap,norm=Normalize(-.08,.08),linewidth=0)
        ax.invert_yaxis()
        ax.axhline(3.5,color="white",lw=1.3);ax.axhline(7.5,color=INK,lw=.8)
        ax.set_xticks(range(3),["B","C","Mean"]);ax.set_yticks(range(9),list(hold.donor)+["Avg"] if j==0 else [""]*9)
        ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=1.3,labelsize=6.1)
        ax.set_title("Test rule "+target,fontsize=7,weight="bold",pad=3)
    ax=fig.add_axes([.875,.103,.102,.139]);ax.set_ylim(8.5,-.5);ax.set_xlim(0,1);ax.axis("off")
    ax.set_title("Discovery-pair\ndisagreements",fontsize=6.25,weight="bold",pad=3)
    for i,r in enumerate(hold.itertuples()):
        ax.text(.5,i,f"{r.disagreements}/{r.splits}",ha="center",va="center",fontsize=6.0,color=INK)
    ax.text(.5,8,f"{hold.disagreements.sum()}/{hold.splits.sum()}",ha="center",va="center",fontsize=6.0,weight="bold",color=INK)
    fig.text(.700,.073,"Selection by B or C, or fixed training mean",ha="center",fontsize=6.05,color=GRAY)
    cb=fig.colorbar(im,cax=fig.add_axes([.543,.042,.148,.008]),orientation="horizontal",ticks=[-.08,0,.08])
    cb.outline.set_visible(False);cb.ax.tick_params(length=2,pad=1,labelsize=6.0)
    fig.text(.716,.046,"Error − fixed RNA error (training SD)",fontsize=6.05,va="center",color=INK)
    fig.text(.716,.028,"Negative favours the column predictor",fontsize=6.05,va="center",color=GRAY)
