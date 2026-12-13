"""Plot the input projections used to locate unpaired blood B cells and ATAC DCs."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
INK = "#20363B"
SUB = "#52666D"
OTHER = "#C0CBCB"
PAL = {"B": "#526AA2", "NK": "#23877F", "Monocytes": "#B36D3B"}
XLIM = (-43., 28.)
YLIM = (-16.5, 54.5)

def data():
    with np.load(HERE/"data/per_cell_readouts.npz", allow_pickle=False) as z:
        xy = z["baseline_pcs"]
        assay = z["assay"]
        typ = z["types"][z["cell_type"]]
    assert xy.shape == (8988, 2) and np.bincount(assay).tolist() == [4644, 4344]
    assert np.sum(typ=="DC") == 193 and np.all(assay[typ=="DC"] == 1)
    return xy, assay, typ

def blood():
    xy, assay, typ = data()
    W, H = 180., 80.
    fig = plt.figure(figsize=(W/25.4, 71/25.4), dpi=150)
    l,b,w,h = 0.,0.,1.,1.
    LINE = "#D4DEDD"
    def axes(x,y,ww,hh):
        return fig.add_axes([l+w*x/W,b+h*(1-(y+hh)/H),w*ww/W,h*hh/H])
    a=axes(0,0,W,H);a.set(xlim=(0,W),ylim=(H,0));a.axis('off')
    def tx(x,y,v,sz=5.8,col=INK,ha='left',bold=False):
        return a.text(x,y,v,fontsize=sz,color=col,ha=ha,va='center',
                      weight='bold' if bold else 'normal')
    def ln(x,y,X,Y,c=LINE,lw=.45):
        a.plot([x,X],[y,Y],lw=lw,c=c,solid_capstyle='butt')
    tx(3,9.15,'Unpaired immune cells',6.4,bold=True)
    # Same limits and unit aspect in both plots. Mark size is in points, not a count.
    for j,(sx,name,n) in enumerate([(3.2,'RNA',4644),(30.8,'ATAC',4344)]):
        tx(sx+12.7,15.1,f'{name} · {n:,}',5.75,SUB,'center',True)
        p=axes(sx,18.1,25.4,25.4);p.set(xlim=XLIM,ylim=YLIM,aspect='equal');p.axis('off')
        mask=assay==j
        p.scatter(*xy[mask&~np.isin(typ,list(PAL))].T,s=.82,color=OTHER,edgecolors='none',alpha=.72)
        for t in ('B','NK','Monocytes'):
            x=xy[mask&(typ==t)];p.scatter(*x.T,s=1.34,color=PAL[t],edgecolors='none',alpha=.87)
    for x,t,n in [(3.8,'B','B'),(10.4,'NK','NK'),(19.6,'Monocytes','Monocytes'),(40.7,'Other','Other')]:
        a.scatter([x],[46.1],s=9,facecolors=PAL.get(t,OTHER),edgecolors='none')
        tx(x+1.75,46.1,n,5.35,SUB)
    ln(6.,39.6,10.5,39.6,SUB,.45);ln(6.,39.6,6.,35.3,SUB,.45)
    tx(11.1,39.6,'PC1',5.05,SUB);tx(6.,34.1,'PC2',5.05,SUB,'center')
    tx(3,51.1,'Same global PCA axes',5.45,SUB)

    return fig


def dendritic():
    xy, assay, typ = data()
    dc = typ == "DC"
    W, H = 180., 54.
    fig = plt.figure(figsize=(W/25.4, 47.5/25.4), dpi=150)
    left,bottom,fw,fh = 0.,0.,1.,1.
    MUT = "#536970"
    RULE = "#D3DEDC"
    DC = "#865E83"
    def axes(x,y,w,h):return fig.add_axes([left+fw*x/W,bottom+fh*(1-(y+h)/H),fw*w/W,fh*h/H])
    bg=axes(0,0,W,H);bg.axis('off');bg.set(xlim=(0,W),ylim=(H,0))
    def t(x,y,s,sz=5.75,c=INK,b=False,ha='left'):
        bg.text(x,y,s,fontsize=sz,color=c,fontweight='bold' if b else 'normal',va='center',ha=ha)
    def rule(x,y,X,Y,c=RULE,lw=.45):bg.plot([x,X],[y,Y],color=c,lw=lw,solid_capstyle='butt')
    # Baseline reference coordinates, full ATAC frame and same square units as panel a.
    ax=axes(4,13.0,34.8,30.5);m=(assay==1)&~dc
    ax.scatter(xy[m,0],xy[m,1],s=.87,c='#B8C1C3',alpha=.65,edgecolors='none',rasterized=False)
    ax.scatter(xy[dc,0],xy[dc,1],s=2.9,c=DC,alpha=.9,edgecolors='white',linewidth=.10,rasterized=False)
    ax.set(xlim=(-43,28),ylim=(-16.5,54.5),aspect='equal');ax.axis('off')
    rule(4.4,42.3,9.1,42.3,MUT,.45);rule(4.4,42.3,4.4,38.,MUT,.45)
    t(9.8,42.25,'PC1',5.05,MUT);t(4.4,36.9,'PC2',5.05,MUT,ha='center')
    return fig
