"""Biological separation, graph structure and exact-pair retrieval on their native units."""
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Rectangle

HERE = Path(__file__).resolve().parents[1]
DATA = HERE / 'data'
INK, TEAL, ORANGE, BLUE = '#19323b', '#087f80', '#b65428', '#37779a'
MUTED, EDGE = '#50656a', '#ccd8d6'
CM = LinearSegmentedColormap.from_list('recall', ['#edf4f2', '#8cc5b8', '#2b8b84', '#145263'])
CHANGE = LinearSegmentedColormap.from_list('paired_change', ['#9a4427','#efeeea','#167675'])
TRACK = {
    'ATAC_RNA':'Blood RNA–ATAC', 'PBMC':'PBMC', 'CL':'Cell lines', 'TI_real':'Embryo',
    'gut':'Gut', 'Immune_human__counts9':'Immune (9 batches)', 'Human_Mouse_Lung__strict13219':'Lung',
    'Human_Mouse':'Human–mouse',
}
METHODS = ['scMACA full','Global PCA','Batch mean','Harmony','Scanorama','fastMNN','ClusterMNN']


def membership_ribbons(axis,counts,colours):
    # Coordinates on each side are fractions of exactly the same 1,857 barcodes.
    keys=['In both','Centroid only','Full only','Outside both']
    fractions=counts/counts.sum()
    def positions(groups):
        result={};top=1.
        for group in groups:
            for key in group:
                result[key]=(top-fractions[key],top)
                top-=fractions[key]
            top-=.055
        return result
    left=positions([keys[:2],keys[2:]])
    right=positions([[keys[0],keys[2]],[keys[1],keys[3]]])
    for k in [keys[3],keys[1],keys[2],keys[0]]:
        a,b=left[k];c,d=right[k]
        verts=[(0,b),(.43,b),(.57,d),(1,d),(1,c),(.57,c),(.43,a),(0,a),(0,b)]
        codes=[MplPath.MOVETO,*[MplPath.CURVE4]*3,MplPath.LINETO,*[MplPath.CURVE4]*3,MplPath.CLOSEPOLY]
        axis.add_patch(PathPatch(MplPath(verts,codes),facecolor=colours[k],edgecolor='white',lw=.3,alpha=.87))
        for x,lo,hi in [(0,a,b),(.97,c,d)]:
            axis.add_patch(Rectangle((x,lo),.03,hi-lo,facecolor=colours[k],edgecolor='none'))
    axis.set(xlim=(-.03,1.03),ylim=(-.08,1.03));axis.axis('off')


def build(fig):
    def ax(x,y,w,h):
        return fig.add_axes([x/180.,1-(y+h)/208.,w/180.,h/208.])
    def label(x,y,s,size=7,**kw):
        fig.text(x/180,1-y/208,s,ha=kw.pop('ha','left'),va='center',fontsize=size,color=kw.pop('color',INK),**kw)
    def panel(x,y,ch,title):
        label(x,y,ch,9.1,weight='bold')
        label(x+6,y,title,8.25,weight='bold')
    def rule(y):
        fig.add_artist(Line2D([.035,.968],[1-y/208]*2,transform=fig.transFigure,lw=.55,color=EDGE))
    def clean(axis):
        axis.spines[['top','right']].set_visible(False)
        axis.tick_params(length=2,width=.55,pad=2,labelsize=6.2)

    panel(5,20,'a','Changes in cell-type structure after scMACA refinement')
    label(7,27,'Largest graph component in 1,857 gut stem cells',7.3,weight='bold')
    g=pd.read_csv(DATA/'s03_gut.csv')
    gut=ax(6,34,37,30)
    entries=[('Outside both','#bbc5c6'),('Centroid only','#ac552d'),('Full only','#515598'),('In both',TEAL)]
    points=g.sample(frac=1,random_state=17)
    gut.scatter(points.PC1,points.PC2,c=points.largest_component_membership.map(dict(entries)),
                s=2,alpha=.8,linewidths=0,rasterized=False)
    gut.set_aspect('equal',adjustable='datalim');gut.set_xticks([]);gut.set_yticks([])
    gut.spines[:].set_visible(False)
    gut.annotate('',(.25,.09),(.06,.09),xycoords='axes fraction',arrowprops={'arrowstyle':'->','lw':.55,'color':MUTED})
    gut.annotate('',(.06,.34),(.06,.09),xycoords='axes fraction',arrowprops={'arrowstyle':'->','lw':.55,'color':MUTED})
    gut.text(.22,.0,'PC1',fontsize=6,transform=gut.transAxes,color=MUTED)
    gut.text(.01,.37,'PC2',fontsize=6,transform=gut.transAxes,color=MUTED)
    counts=g.largest_component_membership.value_counts()
    membership_ribbons(ax(46,37,23,25),counts,dict(entries))
    for col,mode,specific in [(46,'Centroid','Centroid only'),(69,'Full','Full only')]:
        label(col,31,mode,6.4,ha='center',weight='bold')
        label(col,34.7,f'{counts["In both"]+counts[specific]:,} in',6.0,ha='center')
    for j,(cat,col) in enumerate([entries[3],entries[1],entries[2],entries[0]]):
        x=7+(j%2)*31; y=70+(j//2)*4.5
        label(x,y,'●',7,color=col);label(x+3,y,f'{cat} ({(g.largest_component_membership==cat).sum()})',6.0)
    graph=pd.read_csv(DATA/'s03_graph.csv')
    label(73,27,'Full minus centroid scMACA',7.5,weight='bold')
    label(73,31,'* Archived input with incomplete provenance',6.3,color=MUTED)
    order=list(TRACK.values()); endpoints=['silhouette_label_scaled','graph_connectivity']
    display={'Lung':'Human–mouse lung','Human–mouse':'Human–mouse pancreas*'}
    for i,field in enumerate(endpoints):
        a=ax(103+i*40,37,28,31);clean(a)
        a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
        a.axvline(0,lw=.6,c='#acbcb8')
        for j,name in enumerate(order):
            pair=graph[(graph.endpoint_id==field)&(graph['sample']==name)].sort_values('seed').a_minus_b
            yy=len(order)-1-j
            a.plot(pair,[yy,yy],c='#849497',lw=.8)
            for val,m,fc in zip(pair,['o','D'],[TEAL,'white']):
                a.plot(val,yy,m,mec=TEAL,mfc=fc,ms=3,mew=.65,clip_on=False)
        a.set_yticks(range(len(order)),[display.get(s,s) for s in order[::-1]] if not i else ['']*len(order))
        a.set_ylim(-.6,len(order)-.4)
        a.set_xlim((-.0015,.022) if i==0 else (-.405,.02))
        a.set_xticks([0,.01,.02] if i==0 else [-.4,-.2,0])
        a.set_title(['Silhouette','Connectivity'][i],weight='bold',fontsize=6.8,pad=1)
    label(116,75,'●  Seed 1       ◇  Seed 18',6.4,ha='center',color=TEAL)
    rule(80)

    panel(5,85,'b','Separation of ATAC dendritic cells')
    label(7,91,'Unpaired blood  ·  same 193 cells in each row',6.7,color=MUTED)
    blood=pd.read_csv(DATA/'s03_DC.csv')
    blood=blood.sort_values(['scMACA full','archive_index'])
    assert len(blood)==193 and np.array_equal(blood['scMACA full'],blood['scMACA centroid'])
    vals=blood[METHODS].T.to_numpy()
    assert np.all((vals>=.20)&(vals<=.80))
    a=ax(28,99,48,34)
    xx=np.arange(len(blood)+1)-.5; yy=np.arange(len(METHODS)+1)-.5
    a.pcolormesh(xx,yy,vals,cmap=CHANGE,vmin=.2,vmax=.8,shading='flat',rasterized=False)
    a.hlines(yy[1:-1],xx[0],xx[-1],color='white',lw=.55)
    a.set(xlim=(xx[0],xx[-1]),ylim=(yy[-1],yy[0]),xticks=[0,96,192],xticklabels=['1','97','193'])
    a.set_yticks(range(len(METHODS)),['scMACA' if m=='scMACA full' else m for m in METHODS])
    a.tick_params(axis='y',length=0,pad=2,labelsize=6.1);a.tick_params(axis='x',length=2,labelsize=6.1,pad=1)
    a.spines[:].set_visible(False);a.set_xlabel('Cell rank by scMACA silhouette',fontsize=6.5,labelpad=1)
    totals=(vals<.5).sum(axis=1)
    for j,count in enumerate(totals):
        a.text(1.15,j,str(count),va='center',ha='center',transform=a.get_yaxis_transform(),
               fontsize=6.4,weight='bold' if METHODS[j] in ('scMACA full','Scanorama') else 'normal')
    label(83,96,'Cells <0.5',6.2,ha='center')
    label(7,145,'Scaled silhouette',6.2)
    cb=ax(30,144,35,1.5);cb.imshow(np.linspace(0,1,101)[None,:],aspect='auto',cmap=CHANGE,extent=(.2,.8,0,1))
    cb.set_yticks([]);cb.set_xticks([.2,.5,.8],['0.2','0.5','0.8']);cb.tick_params(length=0,labelsize=6,pad=1);cb.spines[:].set_visible(False)

    panel(92,85,'c','Local recovery of paired marrow nuclei')
    label(94,91,'Measured partner among the first 15 neighbours',6.6,color=MUTED)
    binned=pd.read_csv(DATA/'s03_maps.csv')
    recall_views=[('scMACA_top15_percent',CM,(0,100)),('scMACA_minus_Seurat_pp',CHANGE,(-75,75))]
    for j,(value,cmap,(low,high)) in enumerate(recall_views):
        for i,(direction,title) in enumerate([('RNA_to_ATAC','RNA query'),('ATAC_to_RNA','ATAC query')]):
            a=ax(96+29*i,99+j*21,28,20)
            rows=binned[binned.direction==direction]
            assert rows.n_nuclei.min()>=3 and rows[value].between(low,high).all()
            a.scatter(rows.PC1,rows.PC2,c=rows[value],cmap=cmap,norm=Normalize(low,high),
                      marker='h',s=7.3,edgecolors='none')
            a.set_xlim(-15,29);a.set_ylim(-18,24);a.set_aspect('equal')
            a.set_xticks([]);a.set_yticks([]);a.spines[:].set_visible(False)
            if not j:a.set_title(f'{title} (n = {rows.n_nuclei.sum():,})',fontsize=6.4,weight='bold',pad=2)
        y=105+j*21
        label(154,y,'scMACA' if not j else 'scMACA −',6.15,weight='bold')
        label(154,y+3.7,'recall (%)' if not j else 'Seurat CCA (pp)',6.1)
        cb=ax(154,y+6,20,1.6);cb.imshow(np.linspace(0,1,101)[None,:],aspect='auto',cmap=cmap,extent=(low,high,0,1))
        cb.set_yticks([]);cb.set_xticks([low,high] if not j else [low,0,high])
        cb.tick_params(length=0,labelsize=6,pad=1);cb.spines[:].set_visible(False)
    label(96,145,'Input PC1 →    PC2 ↑',6.2,color=MUTED)
    label(128,145,'Bins with ≥3 nuclei',6.2,color=MUTED)
    rule(152)

    panel(5,157,'d','Reciprocal partner ranks in 5,049 marrow nuclei from ten donors')
    grid=pd.read_csv(DATA/'s03_joint.csv')
    bands=['1–15','16–50','51+']
    donor=pd.read_csv(DATA/'s03_donor_recall.csv').pivot(index='donor',columns='method',values='percent')
    assert len(donor)==10 and donor.notna().all().all()
    for i,(method,title) in enumerate([('scMACA_full','scMACA'),('Seurat_CCA','Seurat CCA')]):
        a=ax(15+28*i,167,22,22)
        # As in Figure 4b, RNA queries run left to right and ATAC queries bottom to top.
        block=grid[grid.method==method].pivot(index='ATAC_band',columns='RNA_band',values='donor_weighted_percent').loc[bands,bands]
        assert np.isclose(block.to_numpy().sum(),100) and np.isclose(block.iloc[0,0],donor[method].mean())
        a.imshow(block,cmap=CM,vmin=0,vmax=35,aspect='equal',origin='lower')
        for (r,c),value in np.ndenumerate(block):
            a.text(c,r,f'{value:.1f}',va='center',ha='center',fontsize=6.2,color='white' if value>20 else INK)
        a.set_xticks(range(3),bands);a.set_yticks(range(3),bands if not i else ['']*3)
        a.tick_params(length=0,pad=1,labelsize=6);a.spines[:].set_visible(False)
        a.set_title(title,fontsize=7,weight='bold',pad=2)
    label(40,195,'RNA → ATAC rank',6.6,ha='center')
    label(40,200,'Nuclei (%) · equal donor weights',6.1,ha='center',color=MUTED)
    fig.text(2/180,1-178/208,'ATAC → RNA rank',fontsize=6.6,va='center',rotation=90)
    label(91,164,'Top 15 in both directions',6.8,ha='center',weight='bold')
    a=ax(78,169,29,20);clean(a)
    for _,row in donor.iterrows():
        pair=row[['scMACA_full','Seurat_CCA']]
        a.plot([0,1],pair,color='#9bafb0',lw=.57,zorder=1)
        a.plot(0,pair.iloc[0],'o',ms=2.6,color=TEAL)
        a.plot(1,pair.iloc[1],'D',ms=2.6,color=ORANGE)
    a.set(xlim=(-.25,1.25),ylim=(0,35),xticks=[0,1],xticklabels=['scMACA','Seurat CCA'],yticks=[0,15,30])
    a.set_ylabel('Nuclei (%)',fontsize=6.3,labelpad=1)
    for x,method,col in [(0,'scMACA_full',TEAL),(1,'Seurat_CCA',ORANGE)]:
        label(78+29*(x+.25)/1.5,195.5,f'{donor[method].mean():.2f}%',6.5,ha='center',color=col,weight='bold')
    label(92.5,200,'Mean across donors',6.1,ha='center',color=MUTED)
    label(147,164,'Ranks beyond the top 15',6.8,ha='center',weight='bold')
    m=pd.read_csv(DATA/'s03_missed.csv')
    a=ax(135,169,37,20);clean(a)
    for j,(direction,query) in enumerate([('RNA_to_ATAC','RNA'),('ATAC_to_RNA','ATAC')]):
        for off,(met,co,mark) in zip([.12,-.12],[('scMACA_full',TEAL,'o'),('Seurat_CCA',ORANGE,'D')]):
            row=m[(m.method==met)&(m.direction==direction)].iloc[0];y=1-j+off
            a.plot([row.P10,row.P90],[y]*2,color=co,lw=.65)
            a.plot([row.Q1,row.Q3],[y]*2,color=co,lw=2.6,solid_capstyle='butt')
            a.plot(row.median_rank,y,mark,mec='white',mew=.45,mfc=co,ms=4.3,zorder=3)
    a.set_ylim(-.45,1.45);a.set_xlim(15,340);a.set_xscale('log')
    a.set_yticks([0,1],['ATAC → RNA','RNA → ATAC']);a.set_xticks([20,50,100,300],['20','50','100','300'])
    a.minorticks_off();a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
    label(153.5,195.5,'Partner rank (log scale)',6.2,ha='center',color=MUTED)
    label(125,200,'●  scMACA',6.3,color=TEAL);label(149,200,'◆  Seurat CCA',6.3,color=ORANGE)
