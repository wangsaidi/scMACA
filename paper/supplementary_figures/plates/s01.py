"""Metatype links, cell-line genotype and a worked rare-state rank comparison."""
from pathlib import Path

from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.path import Path as PlotPath
from matplotlib.patches import PathPatch
import numpy as np
import pandas as pd

DATA=Path(__file__).resolve().parents[1]/'data'
INK, MUTED, EDGE = '#19323b','#52656c','#aab9ba'
TEAL, BLUE, ORANGE = '#087f80','#37779a','#b65428'
METHODS = ['scmaca_full_auto','scmaca_centroid_auto','harmony_direct_python_savedPC50',
           'r_fastmnn','scvi','clustermnn_native_nn_graph']
NAMES = ['scMACA full','scMACA centroid','Harmony','fastMNN','scVI','ClusterMNN']


def heading(fig,x,y,letter,title):
    fig.text(x,y,letter,weight='bold',fontsize=11,va='center',color=INK)
    fig.text(x+.032,y,title,weight='bold',fontsize=8.6,va='center',color=INK)


def axis_style(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.spines[['bottom','left']].set(linewidth=.55,color=EDGE)
    ax.tick_params(labelsize=6.2,length=2.2,width=.5,pad=2,color=EDGE)
    ax.set_axisbelow(True)


def line(fig,y):
    fig.add_artist(Line2D([.047,.96],[y,y],transform=fig.transFigure,color='#c5d0d1',lw=.55))


def build(fig):
    edges=pd.read_csv(DATA/'s01_a_matching.csv')
    score=pd.read_csv(DATA/'s01_b_genotype.csv')
    overlap=pd.read_csv(DATA/'s01_c_overlap.csv')
    traced=pd.read_csv(DATA/'s01_c_reference_trace.csv')
    ranks=pd.read_csv(DATA/'s01_d_partner_ranks.csv')
    rare=pd.read_csv(DATA/'s01_d_all_queries.csv')
    heading(fig,.047,.902,'a','Cross-library metatype links')
    heading(fig,.545,.902,'b','Neighbour agreement with the query genotype')
    for i,seed in enumerate([1,18]):
        sub=edges.loc[edges.seed.eq(seed)]
        tile=sub.pivot(index='node_j',columns='node_i',values='threshold')
        one=sub.pivot(index='node_j',columns='node_i',values='one_to_one')
        left=.087+.222*i
        width=.180
        ax=fig.add_axes([left,.684,width,.105])
        ax.imshow(tile.to_numpy(dtype=int),cmap=ListedColormap(['#f0f4f3','#b9dcd5']),
                  vmin=0,vmax=1,aspect='auto',interpolation='nearest')
        rows,cols=np.where(one)
        ax.scatter(cols,rows,marker='D',s=8,color=TEAL,linewidth=0)
        ax.vlines(np.arange(.5,len(tile.columns)-1),-.5,len(tile)-.5,color='white',lw=.45)
        ax.hlines(np.arange(.5,len(tile)-1),-.5,len(tile.columns)-.5,color='white',lw=.45)
        boundary=sub.loc[sub.batch_i.eq(0),'node_i'].nunique()-.5
        ax.axvline(boundary,color=INK,lw=.7)
        ax.set_xticks([0,boundary-.5,boundary+.5,len(tile.columns)-1],
                      [tile.columns[0],tile.columns[int(boundary-.5)],tile.columns[int(boundary+.5)],tile.columns[-1]])
        ax.set_yticks(np.arange(0,len(tile),2),tile.index[::2])
        ax.tick_params(length=0,labelsize=6.1,pad=1.3)
        ax.spines[:].set_visible(False)
        if i==0: ax.set_ylabel('Mixed metatype',fontsize=6.3)
        ax.text(.5,1.46,f'Seed {seed}',transform=ax.transAxes,ha='center',weight='bold',fontsize=7.2)
        if seed==1:
            n0=sub.loc[sub.node_i.eq(0) & sub.threshold]
            assert set(n0.node_j)=={13,19} and n0.loc[n0.one_to_one,'node_j'].tolist()==[19]
            for target in n0.node_j:
                r=tile.index.get_loc(target)
                c=tile.columns.get_loc(0)
                ax.add_patch(Rectangle((c-.46,r-.46),.92,.92,fill=False,edgecolor=ORANGE,lw=1.0))
            ax.text(.5,1.28,'N0 links from Fig. 2a outlined',transform=ax.transAxes,ha='center',
                    color=ORANGE,fontsize=6.1)
        for label,pos in [('293T',(boundary+.5)/(2*len(tile.columns))),('Jurkat',.5+(boundary+.5)/(2*len(tile.columns)))]:
            ax.text(pos,1.10,label,ha='center',transform=ax.transAxes,fontsize=6.2)
        fig.text(left+width/2,.652,'Pure-library metatype ID',ha='center',fontsize=6.0,color=MUTED)
        fig.text(left+width/2,.632,f'{sub.threshold.sum()} threshold  ·  {sub.one_to_one.sum()} one-to-one',
                 ha='center',fontsize=6.7,weight='bold')
    fig.legend(handles=[Patch(facecolor='#b9dcd5',label='Threshold link'),
                        Line2D([],[],marker='D',ls='',ms=3,color=TEAL,label='Also one-to-one')],
               loc='center',bbox_to_anchor=(.285,.610),fontsize=6.1,ncol=2,frameon=False,
               handlelength=1.1,columnspacing=1.2,handletextpad=.35)
    ax=fig.add_axes([.699,.704,.231,.115])
    axis_style(ax)
    for j,(group,seed) in enumerate([('293T',1),('293T',18),('Jurkat',1),('Jurkat',18)]):
        subset=score.query('line==@group and seed==@seed').set_index('arm')
        baseline=subset.loc['no_link','pct']; aligned=subset.loc['threshold','pct']
        y=[3.3,2.45,1.05,.2][j]
        ax.plot([baseline,aligned],[y,y],color=EDGE,lw=1)
        ax.plot(baseline,y,'o',ms=4,mec=MUTED,mfc='white',mew=.8)
        ax.plot(aligned,y,'D',ms=4,mec=TEAL,mfc='#b9dcd5',mew=.7)
        ax.plot(aligned,y,'.',ms=2.1,color=TEAL)
        assert aligned==subset.loc['one_to_one','pct']==100
        assert np.isclose(baseline,100*subset.loc['no_link','matched_slots']/subset.loc['no_link','all_slots'])
        ax.text(-.26,y,f'Seed {seed}',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=6.2)
        ax.text(-.04,y,f'{baseline:.2f}%',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=6.2,color=MUTED)
    ax.set(xlim=(78,102),ylim=(-.3,4.45),yticks=[],xticks=[80,85,90,95,100])
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x',color='#e5ebeb',lw=.45)
    for y,t in [(4.00,'293T · 1,540 cells'),(1.77,'Jurkat · 1,694 cells')]:
        ax.text(-.52,y,t,va='center',weight='bold',fontsize=6.7,transform=ax.get_yaxis_transform())
    ax.set_xlabel('Neighbours matching the query genotype (%)',fontsize=6.6)
    fig.legend(handles=[Line2D([],[],marker='o',ls='',mfc='white',mec=MUTED,ms=4,label='Input PCs'),
                        Line2D([],[],marker='D',ls='',mfc='#b9dcd5',mec=TEAL,ms=4,label='Both rules (100%)')],
               loc='center',bbox_to_anchor=(.759,.645),fontsize=6.2,ncol=2,frameon=False,
               handlelength=1.1,columnspacing=1.0,handletextpad=.25)
    input_matches=traced.loc[traced.arm.eq('no_link'),'reference_line'].eq('293T').sum()
    aligned=traced.loc[traced.arm.ne('no_link')].groupby('arm').reference_line.apply(lambda group: group.eq('293T').sum())
    assert input_matches==14 and (aligned==15).all()
    fig.text(.759,.610,'N13 cell in c    14/15 on input PCs  →  15/15 with either rule',
             ha='center',fontsize=6.25,color=INK)
    line(fig,.585)
    heading(fig,.047,.558,'c','Reference-cell identities across the two matched outputs')
    trace_ax=fig.add_axes([.084,.374,.169,.117])
    order=traced.query("arm!='no_link'").pivot(index='reference_id',columns='arm',values='rank')
    shared=order.dropna()
    for row in shared.itertuples():
        y1,y2=row.threshold,row.one_to_one
        points=[(0,y1),(.42,y1),(.58,y2),(1,y2)]
        path=PlotPath(points,[PlotPath.MOVETO,PlotPath.CURVE4,PlotPath.CURVE4,PlotPath.CURVE4])
        trace_ax.add_patch(PathPatch(path,fill=False,color=TEAL,lw=.78,alpha=.83,zorder=1))
    for x,arm in enumerate(['threshold','one_to_one']):
        trace_ax.vlines(x,1,15,color=EDGE,lw=.65,zorder=0)
        trace_ax.scatter(np.full(len(shared),x),shared[arm],color=TEAL,s=8,lw=0,zorder=4)
        single=order.loc[order[arm].notna() & order.isna().any(axis=1),arm]
        trace_ax.scatter(np.full(len(single),x),single,facecolor='white',edgecolor=MUTED,s=8,lw=.55,zorder=4)
    trace_ax.set(xlim=(-.16,1.16),ylim=(15.8,.2),yticks=[1,5,10,15],
                 xticks=[0,1],xticklabels=['Threshold','One-to-one'])
    trace_ax.spines[:].set_visible(False);trace_ax.tick_params(length=0,labelsize=6.15,pad=1)
    trace_ax.set_ylabel('Neighbour rank',fontsize=6.3,labelpad=1)
    trace_ax.set_title('One N13 cell · seed 1',weight='bold',fontsize=7,loc='left',pad=4)
    fig.text(.168,.335,'9 of 15 reference IDs shared',ha='center',fontsize=6.1,color=TEAL)
    for j,(group,n) in enumerate([('293T',1540),('Jurkat',1694)]):
        ax=fig.add_axes([.346+.321*j,.374,.276,.117]); axis_style(ax)
        for seed,dx,color,hatch in [(1,-.19,TEAL,''),(18,.19,'white','//')]:
            sub=overlap.query('genotype==@group and seed==@seed')
            ax.bar(sub.shared_reference_ids+dx,sub.pct,width=.37,color=color,edgecolor=BLUE if seed==18 else TEAL,
                   linewidth=.6,hatch=hatch)
        ax.set(xlim=(-.65,15.65),ylim=(0,32),xticks=[0,3,6,9,12,15],yticks=[0,10,20,30])
        ax.set_title(f'{group} · {n:,} queries',loc='left',weight='bold',fontsize=7.2,pad=4)
        medians=[]
        for seed in [1,18]:
            ss=overlap.query('genotype==@group and seed==@seed')
            medians.append(int(np.median(np.repeat(ss.shared_reference_ids.to_numpy(),ss.queries.to_numpy()))))
        ax.text(.98,.96,f'Medians {medians[0]} / {medians[1]}',transform=ax.transAxes,
                ha='right',va='top',fontsize=6.1,color=MUTED)
        ax.set_xlabel('Shared IDs among 15 neighbours',fontsize=6.6)
        if j==0: ax.set_ylabel('Queries (%)',fontsize=6.6)
    fig.legend(handles=[Patch(fc=TEAL,ec=TEAL,label='Seed 1'),Patch(fc='white',ec=BLUE,hatch='//',label='Seed 18')],
               loc='center right',bbox_to_anchor=(.945,.541),frameon=False,ncol=2,fontsize=6.3,
               handlelength=1.15,columnspacing=.9)
    line(fig,.310)
    heading(fig,.047,.280,'d','Distance ranks from one simulated rare-state cell to the other 19')
    table=ranks.pivot(index='recipe',columns='true_rank',values='fit_rank').loc[METHODS].sort_index(axis=1)
    mat=table.to_numpy()
    ax=fig.add_axes([.173,.125,.547,.115])
    cmap=LinearSegmentedColormap.from_list('fitted_rank',['#135d64','#72b6ae','#eef4ee'])
    ax.imshow(mat,cmap=cmap,aspect='auto',interpolation='nearest',vmin=1,vmax=19)
    ax.vlines(np.arange(.5,18.5),-.5,5.5,color='white',lw=.4)
    ax.hlines(np.arange(.5,5.5),-.5,18.5,color='white',lw=.4)
    for i in range(6):
        for j in range(19):
            val=int(mat[i,j])
            ax.text(j,i,str(val),ha='center',va='center',fontsize=6.1,color='white' if val<7 else INK)
        rho=np.corrcoef(table.columns.to_numpy(),mat[i])[0,1]
        assert np.isclose(rho,rare.loc[rare.recipe.eq(METHODS[i]) & rare.cell_index.eq(190),'cell_rho'].item(),atol=1e-8)
    ax.set_xticks(np.arange(19),np.arange(1,20));ax.set_yticks(np.arange(6),NAMES)
    ax.tick_params(length=0,pad=2.4,labelsize=6.3);ax.spines[:].set_visible(False)
    ax.set_xlabel('Partner rank in batch-free expected expression (1 = closest)',fontsize=6.5,labelpad=2.5)
    fig.text(.173,.254,'Fitted distance rank',fontsize=6.6,color=MUTED)
    strip=fig.add_axes([.767,.125,.128,.115])
    for i,name in enumerate(METHODS):
        group=rare.loc[rare.recipe.eq(name)].sort_values('cell_index')
        strip.scatter(group.cell_rho,i+np.linspace(-.25,.25,len(group)),s=5,color='#a9babc',lw=0)
        focal=group.loc[group.cell_index.eq(190),'cell_rho'].item()
        strip.scatter(focal,i,s=17,marker='D',facecolor=TEAL,edgecolor=INK,lw=.4,zorder=4)
        strip.text(1.13,i,f'{focal:.3f}',ha='left',va='center',transform=strip.get_yaxis_transform(),fontsize=6.2)
    strip.axvline(0,color=EDGE,lw=.5,zorder=0)
    strip.set(ylim=(5.5,-.5),xlim=(-1.02,1.02),xticks=[-1,0,1],yticks=[])
    strip.spines[['left','top','right']].set_visible(False);strip.spines['bottom'].set_color(EDGE)
    strip.tick_params(axis='x',labelsize=6.1,length=2,pad=1)
    strip.set_xlabel('Spearman ρ',fontsize=6.3,labelpad=2)
    fig.text(.766,.254,'All 20 cells',fontsize=6.45,color=MUTED)
    fig.text(.944,.254,'Focal ρ',fontsize=6.45,color=TEAL,ha='right')
