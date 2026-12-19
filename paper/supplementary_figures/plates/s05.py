"""Lawlor sensitivity of donor protein-response predictions to scoring choices."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE=Path(__file__).resolve().parents[1]
DATA=HERE/"data"
INK,TEAL,RUST,BLUE="#19323b","#087f80","#b65428","#37779a"
PREDICTORS=["choose_B","choose_C","fixed_RNA","fixed_mean"]


def axis(fig, x, y, w, h):
    ax=fig.add_axes([x,y,w,h])
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#99abad")
    ax.spines[["left","bottom"]].set_linewidth(.5)
    ax.tick_params(length=2,pad=2,width=.5,labelsize=6.3,colors=INK)
    return ax


def panel(fig, y, letter, title):
    fig.text(.027,y,letter,va="center",fontsize=11,weight="bold",color=INK)
    fig.text(.061,y,title,va="center",fontsize=8.2,weight="bold",color=INK)


def probe_order(name):
    if name in ("CD25","CD69"):
        return (0, ["CD25","CD69"].index(name), "")
    numeric = re.fullmatch(r"CD(\d+)(.*)",name)
    if numeric:
        return (1,int(numeric[1]),numeric[2])
    return (2,0,name)


def build(fig):
    d=pd.read_csv(DATA/"s05_donor_contrasts.csv")
    p=pd.read_csv(DATA/"s05_probe_scores.csv")
    t=pd.read_csv(DATA/"s05_heldout_donors.csv")
    panel(fig,.907,"a","Differences in CD25 and CD69 response errors by donor")
    assert np.allclose(d.training_minus_matched,d.training-d.own)
    assert np.allclose(d.exchanged_minus_matched,d.swapped-d.own)
    cols=[(model,pop) for model in ["knn","sclinear"] for pop in ["all","fixed_T_mix"]]
    cm=LinearSegmentedColormap.from_list("matched_advantage",[RUST,"#fbfbf7",TEAL])
    vmax=.30
    norm=AsinhNorm(linear_width=.027,vmin=-vmax,vmax=vmax)
    for i,(value,label) in enumerate([("training_minus_matched","Training-mean error − matched RNA error"),
                                      ("exchanged_minus_matched","Exchanged RNA error − matched RNA error")]):
        ax=fig.add_axes([.115+i*.446,.651,.334,.185])
        vals=d.query("definition=='C'").pivot(index="target",columns=["method","population"],values=value).loc[:,cols]
        means=d.groupby(["definition","method","population"])[value].mean().unstack(["method","population"]).loc[["B","C"],cols]
        matrix=np.vstack([vals,means])
        assert abs(matrix).max() <= vmax
        im=ax.imshow(matrix,cmap=cm,norm=norm,aspect="auto",interpolation="nearest")
        ax.axvline(1.5,color="white",lw=3)
        ax.axhline(9.5,color="white",lw=2)
        for rr in range(2):
            for cc in range(4):
                ax.text(cc,10+rr,f"{means.iloc[rr,cc]:+.3f}",ha="center",va="center",fontsize=6.0,color=INK)
        ax.set(xticks=range(4),xticklabels=["Observed","Fixed T","Observed","Fixed T"],
               yticks=range(12),yticklabels=[s.split("_")[-1] for s in vals.index]+["Mean B","Mean C"])
        ax.tick_params(length=0,labelsize=6.2,pad=2,colors=INK)
        if i==0:ax.set_ylabel("Lawlor donor (rule C)",fontsize=6.7)
        for sp in ax.spines.values():sp.set_visible(False)
        ax.set_title(label,fontsize=7.1,weight="bold",pad=14,color=INK)
        for j,s in enumerate(["30-NN","scLinear"]):
            ax.text(.25+.50*j,1.037,s,transform=ax.transAxes,ha="center",fontsize=6.5)
    cb=fig.colorbar(im,cax=fig.add_axes([.141,.607,.273,.01]),orientation="horizontal",
                    ticks=[-.3,-.03,0,.03,.3])
    cb.set_ticklabels(["−0.30","−0.03","0","0.03","0.30"])
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=6.1,length=2,pad=1);cb.outline.set_visible(False)
    fig.text(.434,.612,"Error difference (normalised ADT)     Positive values favour matched RNA",va="center",fontsize=6.5,color=INK)
    panel(fig,.555,"b","Run-aggregation effects across 39 surface-protein probes")
    groups=[("CD3_CD28","30-NN"),("CD3_CD28","scLinear"),("LPS","30-NN"),("LPS","scLinear")]
    p=p.copy()
    p["protein"]=p.probe.str.rsplit("-",n=1).str[0].str.split("_").str[0]
    assert p.protein.nunique()==39
    proteins=sorted(p.protein.unique(),key=probe_order)
    matrices=[]
    for stim,model in groups:
        rows=p[(p.setting==stim)&(p.method==model)].set_index("protein").loc[proteins]
        matrices.append(rows[["training_minus_matched_B","training_minus_matched_C"]].to_numpy().T)
    ax=fig.add_axes([.195,.364,.712,.141])
    mat=np.vstack(matrices)
    assert np.max(abs(mat)) <= vmax
    ax.imshow(mat,cmap=cm,norm=norm,aspect="auto",interpolation="nearest")
    for idx,rows in enumerate(matrices):
        switched=np.flatnonzero(rows[0]*rows[1]<0)
        for x in switched:
            ax.add_patch(Rectangle((x-.45,2*idx-.45),.90,1.90,fill=False,ec=INK,lw=.58))
        ax.text(1.035,2*idx+.50,str(len(switched)),transform=ax.get_yaxis_transform(),ha="center",
                va="center",fontsize=6.7,color=INK,weight="bold")
        ax.text(-.065,2*idx+.5,groups[idx][1],transform=ax.get_yaxis_transform(),
                ha="right",va="center",fontsize=6.2,color=INK)
    for split in [1.5,3.5,5.5]:
        ax.axhline(split,color="white",lw=1.8 if split==3.5 else .95)
    ax.axvline(1.5,color="white",lw=1)
    ax.set(yticks=range(8),yticklabels=["B","C"]*4,xticks=np.arange(len(proteins)),xticklabels=proteins)
    ax.tick_params(length=0,labelsize=6,pad=1.5)
    ax.tick_params(axis="x",pad=3.5)
    for lbl in ax.get_xticklabels():
        lbl.set_rotation(84)
        lbl.set_ha("right")
        lbl.set_va("center")
        lbl.set_rotation_mode("anchor")
        if lbl.get_text() in ("CD25","CD69"):
            lbl.set_weight("bold")
    for sp in ax.spines.values():sp.set_visible(False)
    for y,stim in [(1.5,"Anti-CD3/\nCD28"),(5.5,"LPS")]:
        ax.text(-.183,y,stim,transform=ax.get_yaxis_transform(),ha="right",va="center",
                fontsize=6.5,weight="bold",color=INK)
    fig.text(.195,.519,"Training-mean error − matched RNA error",fontsize=6.5,color=INK)
    fig.text(.932,.522,"Switches\n(of 39)",va="center",ha="center",fontsize=6.1,color=INK)
    fig.legend(handles=[Rectangle((0,0),1,1,facecolor="white",edgecolor=INK,lw=.8,
                                  label="Preference switches between B and C")],
               loc="center right",bbox_to_anchor=(.885,.524),frameon=False,fontsize=6.1,
               handlelength=.75,handletextpad=.35,borderaxespad=0)
    panel(fig,.267,"c","CD25 and CD69 prediction in held-out donors")
    for i,(stim,rule) in enumerate([("CD3_CD28","B"),("CD3_CD28","C"),("LPS","B"),("LPS","C")]):
        ax=axis(fig,.102+.222*i,.091,.182,.119)
        group=t[t.stimulus==stim].sort_values("target")
        assert group.target.nunique()==len(group)==10
        scores=group[[model+"_test_"+rule for model in PREDICTORS]].to_numpy()
        assert scores.min()>=0 and scores.max()<.36
        for vals in scores:
            ax.plot(range(4),vals,marker="o",ms=2.15,mec="#8aa1a2",mew=.45,mfc="white",
                    color="#aababb",lw=.51,zorder=2)
        ax.plot(range(4),scores.mean(axis=0),lw=1.1,marker="D",ms=3.5,mec=TEAL,mfc=TEAL,color=TEAL,zorder=4)
        ax.set(xlim=(-.20,3.20),xticks=range(4),xticklabels=["B","C","RNA","Mean"],
               ylim=(0,.36),yticks=[0,.15,.30],yticklabels=["0","0.15","0.30"])
        ax.set_title("Test rule "+rule,fontsize=6.7,pad=3)
        if i:ax.tick_params(axis="y",labelleft=False)
        else:ax.set_ylabel("Held-out error\n(normalised ADT)",fontsize=6.5)
    for x,s in [(.343,"Anti-CD3/CD28"),(.747,"LPS")]:
        fig.text(x,.239,s,ha="center",fontsize=7.2,weight="bold",color=INK)
    fig.text(.526,.045,"B and C select between RNA (30-NN) and Mean (training mean)",
             ha="center",fontsize=6.5,color=INK)
    fig.legend(handles=[Line2D([],[],ls="none",marker="o",ms=3,mfc="white",mec="#79929a",label="Donor"),
                        Line2D([],[],ls="none",marker="D",ms=3,color=TEAL,label="Equal-donor mean")],
               loc="center right",bbox_to_anchor=(.96,.269),ncols=2,frameon=False,fontsize=6.2,
               handlelength=1,handletextpad=.3,columnspacing=1,borderaxespad=0)
