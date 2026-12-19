"""Separate the cluster-count intervention, fitted geometry and scoring-width controls."""
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib import colors
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

DATA=Path(__file__).resolve().parents[1]/'data'
INK, GREY, EDGE = '#19323b','#566970','#abb8ba'
TEAL, BLUE, ORANGE = '#087f80','#37779a','#b65428'
SCENARIOS=['partial_overlap','opposing_shift','branch_missing']
NAMES=['Partial overlap','Opposing shifts','Branch gaps']
LEFT=[.238,.488,.738]
WIDTH=.217


def head(fig,y,letter,title):
    fig.text(.047,y,letter,va='center',weight='bold',fontsize=11,color=INK)
    fig.text(.080,y,title,va='center',weight='bold',fontsize=8.6,color=INK)


def axes(fig,x,y,width,height):
    ax=fig.add_axes([x,y,width,height])
    ax.spines[['left','top','right']].set_visible(False)
    ax.spines['bottom'].set(linewidth=.55,color=EDGE)
    ax.tick_params(axis='x',labelsize=6.1,length=2,width=.5,color=EDGE,pad=2)
    ax.tick_params(axis='y',labelsize=6.4,length=0,pad=5)
    return ax


def midrule(fig,y):
    fig.add_artist(Line2D([.047,.96],[y,y],transform=fig.transFigure,color='#c5d0d1',lw=.55))


def legend(fig,y,styles,fontsize=6.3):
    handles=[Line2D([],[],ls='',marker=m,mfc=fc,mec=ec,mew=.8,ms=4.4,label=t) for (m,fc,ec,t) in styles]
    fig.legend(handles=handles,loc='center right',bbox_to_anchor=(.955,y),frameon=False,
               ncol=len(styles),handlelength=.95,columnspacing=1.15,handletextpad=.4,fontsize=fontsize)


def build(fig):
    count=pd.read_csv(DATA/'s02_a_count_rules.csv')
    native=pd.read_csv(DATA/'s02_b_native_contrasts.csv')
    inp=pd.read_csv(DATA/'s02_b_native_inputs.csv')
    external=pd.read_csv(DATA/'s02_c_scoring_width.csv')
    structs=pd.read_csv(DATA/'s02_d_structure.csv')
    states=pd.read_csv(DATA/'s02_d_state.csv')
    head(fig,.902,'a','Lower and upper bounds versus the original cluster-count rule')
    cols=['initial_K_differs','final_partition_differs','distance_rank_disagreement']
    labels=['Initial count changed','Final grouping changed','Within-batch rank change']
    count_map=colors.LinearSegmentedColormap.from_list('counts',['#f5f7f5','#8ec2b6','#11675f'])
    distance_map=colors.LinearSegmentedColormap.from_list('rank_changes',['#f8f6f3','#d7aa80','#98512d'])
    for j,(col,label) in enumerate(zip(cols,labels)):
        ax=fig.add_axes([LEFT[j],.750,.174,.092])
        order=pd.MultiIndex.from_product([SCENARIOS,['lower','upper']],names=['family','comparison'])
        table=count.pivot(index=['family','comparison'],columns='input_number',values=col).loc[order]
        cmap=count_map if j<2 else distance_map
        limit=6 if j<2 else .2
        assert table.shape==(6,10) and 0<=table.min().min() and table.max().max()<=limit
        for yi,row in enumerate(table.to_numpy()):
            for xi,value in enumerate(row):
                ax.add_patch(Rectangle((xi-.48,yi-.47),.96,.94,facecolor=cmap(value/limit),edgecolor='none'))
            mean=float(row.mean())
            mean_label='<.001' if j==2 and 0<mean<.001 else format(mean,'.1f' if j<2 else '.3f')
            ax.text(1.04,yi,mean_label,ha='left',va='center',
                    fontsize=6.0,transform=ax.get_yaxis_transform())
        ax.hlines([1.5,3.5],-.5,9.5,colors='white',lw=1.7)
        ax.set(xlim=(-.5,9.5),ylim=(5.5,-.5),xticks=[0,4,9],xticklabels=[1,5,10],yticks=[])
        ax.spines[:].set_visible(False);ax.tick_params(length=0,labelsize=6.1,pad=1)
        ax.set_title(label,loc='left',weight='bold',fontsize=6.75,pad=3)
        ax.text(1.04,1.06,'Mean',transform=ax.transAxes,ha='left',va='bottom',fontsize=6.1,color=GREY)
        if j==0:
            for row_index,name in enumerate(NAMES):
                ax.text(-.39,row_index*2+.5,name,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=6.6)
                for off,rule in enumerate(['Lower','Upper']):
                    ax.text(-.035,row_index*2+off,rule,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=6.0,color=GREY)
        fig.text(LEFT[j]+.085,.717,'Simulated input',ha='center',fontsize=6.0,color=GREY)
    for x,cmap,lo,hi,unit in [(.246,count_map,'0','6','changed batch–seed pairs'),(.734,distance_map,'0','0.2','1 − ρ vs original rule')]:
        strip=fig.add_axes([x,.869,.084,.006]);strip.imshow(np.linspace(0,1,64)[None,:],aspect='auto',cmap=cmap);strip.axis('off')
        fig.text(x-.005,.872,lo,va='center',ha='right',fontsize=6,color=GREY)
        fig.text(x+.089,.872,hi+'  '+unit,va='center',fontsize=6,color=GREY)
    midrule(fig,.685)
    head(fig,.660,'b','Within-state distance fidelity')
    contrast=['savedPC_centering_vs_PCA','savedPC_Harmony_vs_PCA','full_vs_centroid_mode','one_to_one_vs_threshold']
    row_names=['Centring − global PCA','Harmony − global PCA','Full − centroid scMACA','One-to-one − threshold']
    for j,(fam,name) in enumerate(zip(SCENARIOS,NAMES)):
        ax=axes(fig,LEFT[j],.511,WIDTH,.104)
        ax.axvline(0,color=EDGE,lw=.55)
        for i,rule in enumerate(contrast):
            sub=inp.loc[inp.family.eq(fam)&inp.contrast.eq(rule)].sort_values('input_ordinal')
            s=native.loc[native.family.eq(fam)&native.contrast.eq(rule)].iloc[0]
            y=3-i
            ax.scatter(sub.paired_difference,y+np.linspace(-.16,.16,len(sub)),color='#bdcccc',s=5,linewidth=0)
            ax.plot([s.interval_low,s.interval_high],[y,y],lw=1.1,color=INK)
            ax.plot(s['mean'],y,'D',ms=3.4,mec=INK,mfc=TEAL,mew=.5)
        ax.set(xlim=(-.105,.077),xticks=[-.08,0,.06],ylim=(-.5,3.5),yticks=[3,2,1,0],yticklabels=row_names if j==0 else [])
        ax.set_title(name,loc='left',fontsize=7,weight='bold',pad=3)
    fig.text(.596,.473,'Within-state distance correlation, first minus second',ha='center',fontsize=6.7)
    midrule(fig,.457)
    head(fig,.431,'c','Full scMACA versus fastMNN and ClusterMNN at two scoring widths')
    legend(fig,.402,[('o','white',BLUE,'Common · paired'),('s',ORANGE,ORANGE,'Native · paired'),
                     ('^','white',ORANGE,'Native only')])
    methods=['r_fastmnn','r_fastmnn_auto','clustermnn_shared_fixed012_nodes','clustermnn_native_nn_graph']
    mlabels=['fastMNN · fixed order','fastMNN · auto order','ClusterMNN · shared nodes','ClusterMNN · native graph']
    for j,(fam,name) in enumerate(zip(SCENARIOS,NAMES)):
        ax=axes(fig,LEFT[j],.279,WIDTH,.088)
        ax.axvline(0,lw=.55,color=EDGE)
        for i,m in enumerate(methods):
            sub=external.loc[external.family.eq(fam)&external.comparator.eq(m)]
            sub=sub.sort_values('input_id')
            paired=sub.dropna(subset=['common_width_difference','native_width_difference'])
            unpaired=sub.loc[sub.common_width_difference.isna() & sub.native_width_difference.notna()]
            x=paired[['common_width_difference','native_width_difference']].mean().to_numpy()
            for pos,obs in enumerate(sub.itertuples()):
                yy=3-i+(pos-4.5)*.045
                v=[obs.common_width_difference,obs.native_width_difference]
                if np.isfinite(v).all(): ax.plot(v,[yy,yy],lw=.43,color='#bdc7c8',zorder=1)
                if np.isfinite(v[1]):
                    shape='s' if np.isfinite(v[0]) else '^'
                    ax.plot(v[1],yy,shape,ms=1.95,color='#bcaa98',mew=0,zorder=2)
            if np.isfinite(x).all():ax.plot(x,[3-i]*2,lw=.8,color=GREY,zorder=3)
            if np.isfinite(x[0]):ax.plot(x[0],3-i,'o',ms=4,mec=BLUE,mfc='white',mew=.9,zorder=4)
            if np.isfinite(x[1]):ax.plot(x[1],3-i,'s',ms=3.4,mec=ORANGE,mfc=ORANGE,mew=.65,zorder=4)
            if len(unpaired):
                ax.plot(unpaired.native_width_difference.mean(),3-i-.11,'^',ms=4.1,
                        mfc='white',mec=ORANGE,mew=.8,zorder=5)
        ax.set(xlim=(-.49,.13),xticks=[-.4,-.2,0,.1],ylim=(-.5,3.5),yticks=[3,2,1,0],yticklabels=mlabels if j==0 else [])
        ax.set_title(f'{name} · {6 if j==2 else 10} eligible inputs',
                     loc='left',fontsize=6.8,weight='bold',pad=3)
    fig.text(.595,.244,'Within-state distance correlation, full scMACA minus comparator',fontsize=6.6,ha='center')
    fig.text(.238,.225,'Native graph, paired / native-only inputs     Partial overlap 1/9     Opposing shifts 7/3     Branch gaps 0/6',
             fontsize=6.1,color=GREY)
    midrule(fig,.211)
    head(fig,.188,'d','State-specific responses to scoring width in fixed Harmony fits')
    state_sets=[['shared_A','shared_B','rare_specific_C'],['type_A','type_B','type_C'],['trunk','A','B']]
    display=[['Mean','Shared A','Shared B','Rare C'],['Mean','Type A','Type B','Type C'],['Mean','Trunk','Branch A','Branch B']]
    for i,(fam,title) in enumerate(zip(SCENARIOS,NAMES)):
        ax=axes(fig,.137+.311*i,.060,.191,.075)
        ax.axhspan(2.55,3.45,color='#edf2f1',zorder=0)
        ax.axvline(0,lw=.65,color='#7c9291',zorder=1)
        blocks=[structs.loc[structs.scenario.eq(fam)]]
        blocks.extend(states.loc[states.scenario.eq(fam)&states.state.eq(st)] for st in state_sets[i])
        for j,block in enumerate(blocks):
            pairs=block.pivot(index='structure_seed',columns='method_seed',values='native_minus_common')*1000
            assert pairs.shape==(10,2) and pairs.notna().all().all()
            for pos,vals in enumerate(pairs[[1,18]].to_numpy()):
                y=3-j+(pos-4.5)*.052
                ax.plot(vals,[y,y],lw=.4,color=EDGE)
                ax.plot(vals[0],y,'o',ms=2.25,mfc=TEAL,mec=TEAL,mew=.4)
                ax.plot(vals[1],y,'D',ms=2.4,mfc='white',mec=BLUE,mew=.48)
        ax.set(xlim=(-9.5,36),xticks=[-5,0,15,30],ylim=(-.52,3.50),yticks=[3,2,1,0],yticklabels=display[i])
        ax.tick_params(axis='y',pad=2.3,labelsize=6.0)
        ax.set_title(title,fontsize=6.85,weight='bold',pad=3)
    legend(fig,.162,[('o',TEAL,TEAL,'Seed 1'),('D','white',BLUE,'Seed 18')],fontsize=6.0)
    fig.text(.515,.024,'Noise-by-input-width contrast, native − common scoring (thousandths)',ha='center',fontsize=6.4,color=GREY)
