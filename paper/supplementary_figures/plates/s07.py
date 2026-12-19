"""AIM-seq donor-transfer controls."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.patches import Patch


OUT=Path(__file__).resolve().parents[1]
DATA=OUT/"data"
INK, TEAL, ORANGE, BLUE, GRAY, LINE = "#19323b", "#087f80", "#b65428", "#37779a", "#667b80", "#c9d2d4"
CONTRASTS=["positive_minus_mock","positive_minus_negative","negative_minus_mock"]
NAMES=["AIM+ vs mock","AIM+ vs AIM−","AIM− vs mock"]
MODELS=["30-neighbour transfer","scLinear"]


def axis(fig,x,y,w,h):
    ax=fig.add_axes([x,y,w,h]); ax.spines[["top","right"]].set_visible(False)
    for side in ["bottom","left"]: ax.spines[side].set(color="#809598",lw=.55)
    ax.tick_params(labelsize=6.4,length=2.25,width=.5,pad=2,colors=INK)
    return ax


def heading(fig,y,letter,label):
    fig.text(.028,y,letter,va="center",fontsize=11,weight="bold",color=INK)
    fig.text(.06,y,label,va="center",fontsize=8.3,weight="bold",color=INK)


def key(fig,x,y,entries):
    handles=[Line2D([],[],marker=m,mfc="white" if hollow else c,mec=c,
                    mew=.7,ms=4.1,ls="",label=txt) for txt,c,m,hollow in entries]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(x,y),frameon=False,borderaxespad=0,
               ncol=len(entries),fontsize=6.2,handlelength=1.1,columnspacing=1.1,handletextpad=.3)


def build(fig):
    people, omit, probes=[pd.read_csv(DATA/f"s07_{item}.csv") for item in ("donors","omissions","probes")]
    heading(fig,.904,"a","Protein-response error after exchanging donor RNA predictions")
    key(fig,.557,.885,[("Individual donor",GRAY,"o",True),("Five-donor mean",INK,"D",False)])
    for i,(contrast,title) in enumerate(zip(CONTRASTS,NAMES)):
        ax=axis(fig,.103+i*.307,.730,.248,.111)
        sub=people.query("seed==1 and contrast==@contrast and method==@MODELS[0]")
        fields=["training_abs_error","own_abs_error","swapped_abs_error"]
        colors=[BLUE,TEAL,ORANGE];xx=np.arange(3)
        for _,row in sub.iterrows():
            vals=row[fields].to_numpy(dtype=float)
            ax.plot(xx,vals,lw=.65,color=LINE,zorder=1)
            for k,val in enumerate(vals):ax.scatter(k,val,s=11,edgecolor=colors[k],facecolor="white",lw=.65,zorder=2)
        assert len(sub)==sub.donor.nunique()==5 and sub[fields].notna().all().all()
        means=sub[fields].mean()
        ax.scatter(xx,means,color=INK,s=15,marker="D",zorder=3)
        ax.set_title(title,fontsize=7.2,loc="left",color=INK,weight="bold",pad=3)
        ax.set(ylim=(0,.065),xlim=(-.32,2.32));ax.set_xticks(xx,["Training\nmean","Matched\nRNA","Exchanged\nRNA"])
        # Show means at the same precision when contrasts are too small to resolve by eye.
        for k,mean in enumerate(means):
            xpos=fig.transFigure.inverted().transform(ax.transData.transform((k,0)))[0]
            fig.text(xpos,.693,f"{mean:.4f}",ha="center",va="center",fontsize=6.4,weight="bold",color=INK)
        ax.set_yticks([0,.02,.04,.06])
        if i==0:ax.set_ylabel("Mean absolute error\n(log1p ADT)",fontsize=6.6)
        else:ax.tick_params(axis="y",labelleft=False)

    heading(fig,.649,"b","Reference preference across 125 antibodies and five donors")
    ordered=[(ct,model,seed) for ct in CONTRASTS for model in MODELS for seed in [1,18]]
    def target_number(name):
        code=re.match(r"^CD(\d+)",name)
        return (0,int(code[1]),name) if code else (1,0,name)
    targets=sorted(probes.probe.unique(),key=target_number)
    tq=probes.own_minus_training<0
    eq=probes.swapped_minus_own>0
    classes=np.select([tq & eq,tq,eq],[0,1,2],default=3)
    profile=probes.assign(preference=classes).pivot(index=["contrast","method","seed"],
                                                    columns="probe",values="preference").reindex(index=ordered,columns=targets)
    assert profile.shape==(12,125) and not profile.isna().any().any()
    colors=["#087f80","#8bb7c9","#ca8760","#e7e5e0"]
    probe_map=fig.add_axes([.199,.438,.452,.137])
    probe_map.pcolormesh(np.arange(126)-.5,np.arange(13)-.5,profile,cmap=ListedColormap(colors),vmin=-.5,vmax=3.5,linewidth=0)
    probe_map.invert_yaxis()
    marker_names=["CD3_prot","CD56_prot","CD127_or_IL-7Ra_prot","CD279_prot"]
    probe_map.set_xticks([targets.index(s) for s in marker_names],[s.split("_")[0] for s in marker_names])
    probe_map.set_yticks([]);probe_map.tick_params(length=2,labelsize=6.1,pad=1.5)
    probe_map.spines[:].set_visible(False)
    for boundary in [1.5,3.5,5.5,7.5,9.5]:
        probe_map.axhline(boundary,color="white",lw=.95 if boundary in [3.5,7.5] else .48)
    for i,ct in enumerate(NAMES):
        probe_map.text(-.17,4*i+1.5,ct,transform=probe_map.get_yaxis_transform(),ha="right",va="center",fontsize=6.25)
        for j,label in enumerate(["30-NN","scLinear"]):
            probe_map.text(-.018,4*i+2*j+.5,label,transform=probe_map.get_yaxis_transform(),ha="right",va="center",fontsize=6.05)
    probe_map.set_title("Lower error with matched RNA",fontsize=7.0,weight="bold",pad=4)
    fig.legend(handles=[Patch(facecolor=c,edgecolor="#73858a" if i==3 else "none",linewidth=.35,label=text)
                       for i,(c,text) in enumerate(zip(colors,["Both","Training only","Exchange only","Neither"]))],
               loc="center",bbox_to_anchor=(.425,.397),frameon=False,ncol=4,fontsize=6.1,
               handlelength=.85,handletextpad=.32,columnspacing=.85)
    donor_ids=sorted(people.donor.unique())
    for k,(field,sign,title) in enumerate([("own_minus_training",-1,"Training − RNA"),("swapped_minus_own",1,"Exchange − RNA")]):
        ax=axis(fig,.682+k*.155,.438,.132,.137)
        ax.axvline(0,color="#9baaad",lw=.65,ls=":")
        for r,(ct,model,seed) in enumerate(ordered):
            vals=people.loc[(people.contrast==ct)&(people.method==model)&(people.seed==seed)].set_index("donor").loc[donor_ids,field]*sign*1000
            ax.scatter(vals,r+np.linspace(-.13,.13,5),s=6.3,facecolor="#83a9ad" if seed==1 else "white",edgecolor="#526f76",lw=.43,zorder=3)
            ax.scatter(vals.mean(),r,s=9.0,marker="D",color=INK,edgecolor="white",lw=.3,zorder=4)
        for y in [3.5,7.5]: ax.axhline(y,color=LINE,lw=.6)
        ax.set(ylim=(11.5,-.5),xlim=(-8,28),yticks=[]);ax.set_xticks([-5,0,10,20])
        ax.set_title(title,fontsize=6.7,weight="bold",pad=4);ax.spines["left"].set_visible(False)
    fig.text(.82,.399,"Donor error contrast (×1,000)",fontsize=6.1,ha="center")
    fig.text(.20,.376,"In b and c, seed 1 is above seed 18 for each model.",fontsize=6.2,color=GRAY)
    key(fig,.73,.384,[("Five-donor mean",INK,"D",False)])

    heading(fig,.333,"c","Influence of omitting the same donor from each contrast")
    selection_names=["recipient_only","both_pair_roles"]
    refs=[("training_minus_own","Training mean − matched RNA"),("swapped_minus_own","Exchanged − matched RNA")]
    baselines=omit.query("selection=='full'").set_index(["contrast","method","seed"])
    restricted=omit.query("selection!='full'").copy()
    restricted["omitted"]=pd.to_numeric(restricted.omitted)
    cols=[(which,donor) for which in selection_names for donor in donor_ids]
    code=LinearSegmentedColormap.from_list("aim_influence",["#ad562c","#f5f4ef","#167a80"])
    for j,(metric,title) in enumerate(refs):
        alt=restricted.pivot(index=["contrast","method","seed"],columns=["selection","omitted"],values=metric)
        alt=alt.reindex(index=ordered,columns=cols)
        full=baselines[metric].reindex(ordered)
        delta=alt.sub(full,axis=0)*1000
        reverse=(alt>0).ne(full>0,axis=0)
        assert np.max(np.abs(delta.to_numpy()))<6
        assert int(reverse.sum().sum())==[18,0][j]
        for seed in (1,18):
            subset=reverse.loc[[(CONTRASTS[2],model,seed) for model in MODELS]]
            assert subset.size==20 and int(subset.to_numpy().sum())==[9,0][j]
        ax=fig.add_axes([.197+j*.399,.118,.354,.129])
        im=ax.pcolormesh(np.arange(11)-.5,np.arange(13)-.5,delta,cmap=code,vmin=-6,vmax=6,linewidth=0)
        ax.invert_yaxis()
        rr,cc=np.where(reverse)
        if len(rr):ax.scatter(cc,rr,s=6.5,facecolors="none",edgecolors=INK,lw=.62,marker="o")
        for br in [1.5,3.5,5.5,7.5,9.5]:ax.axhline(br,color="white",lw=1.0 if br in [3.5,7.5] else .42)
        ax.axvline(4.5,color="white",lw=2)
        ax.spines[:].set_visible(False)
        ax.set_xticks(range(10),[str(i+1) for i in range(5)]*2);ax.tick_params(length=0,pad=2,labelsize=6.2);ax.set_yticks([])
        ax.text(.25,1.055,"Omit recipient",ha="center",fontsize=6.4,transform=ax.transAxes)
        ax.text(.75,1.055,"Omit both roles",ha="center",fontsize=6.4,transform=ax.transAxes)
        fig.text(.374+j*.399,.294,title,ha="center",fontsize=7.15,weight="bold")
        if not j:
            for i,ct in enumerate(NAMES):
                ax.text(-.206,4*i+1.5,ct,transform=ax.get_yaxis_transform(),ha="right",va="center",fontsize=6.25)
                for m,label in enumerate(["30-NN","scLinear"]):
                    ax.text(-.022,4*i+2*m+.5,label,transform=ax.get_yaxis_transform(),ha="right",va="center",fontsize=6.05)
    fig.text(.574,.088,"Omitted donor",ha="center",fontsize=6.5)
    cb=fig.colorbar(im,cax=fig.add_axes([.201,.056,.164,.010]),orientation="horizontal",ticks=[-6,0,6])
    cb.outline.set_visible(False);cb.ax.tick_params(length=2,pad=1,labelsize=6.1)
    fig.text(.38,.061,"Change from five-donor mean (×1,000)",fontsize=6.2,va="center")
    fig.legend(handles=[Line2D([],[],ls="",marker="o",ms=3.2,mfc="none",mec=INK,mew=.7,label="Preferred predictor reverses")],
               loc="center right",bbox_to_anchor=(.968,.061),frameon=False,fontsize=6.2,handlelength=.8,handletextpad=.4)
