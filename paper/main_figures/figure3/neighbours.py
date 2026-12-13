"""Cross-assay reference identity, first-neighbour retrieval and same-ID protein evidence."""
from pathlib import Path
from functools import lru_cache
import csv
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch,Rectangle

ROOT=Path(__file__).resolve().parent
def data_dir():
    return ROOT/'data'
W,H=132.,82.
TYPE=['B','NK','Effector CD8+ T','Naive CD8+ T','Naive CD4+ T','Effector CD4+ T','Monocytes','DC']
AB=['B','NK','E8','N8','N4','E4','Mo','DC']
METHOD=('scMACA full','Batch mean')
I='#1E383B';SUB='#4A6063';LINE='#CCD9D7';FULL='#087C7B';BATCH='#A65F38'
BLUE='#526CAA';T='#679E8F';OTHER='#B97A55';PALE='#D6DDDB'
MAP=LinearSegmentedColormap.from_list('difference',['#AE6043','#F7F6ED','#137D79'])
NORM=Normalize(-.45,.45)
@lru_cache(None)
def data():
    p=data_dir()
    with np.load(p/'per_cell_readouts.npz') as z:
        g=z['assay'];t=np.array([TYPE.index(s) for s in z['types'][z['cell_type']]])
        xy=z['baseline_pcs'];v=np.stack([z[a] for a in ['mscmaca_original_raw_full__1__vote','mbatchmean__1__vote']])
    with np.load(p/'a2_B_neighbours.npz') as z:r=z['ranks']
    with np.load(p/'protein_context.npz') as z:
        assert list(z['markers'].astype(str))==['CD19','CD20']
        protein=z['within_assay_percentile'];values=z['values']
    assert r.shape==(2,8988,15) and np.all(g[r]!=g[None,:,None])
    matched=t[r]==t[None,:,None];assert np.allclose(matched[:,t<7].mean(2),v[:,t<7],rtol=0,atol=5e-8)
    outputs=[]
    for q in (0,1):
        names=t[r];ix=np.flatnonzero((g==q)&(t==0));first=ix[0];bg=np.flatnonzero(g!=q)
        raw=np.array([[np.bincount(names[m,(g==q)&(t==j)].ravel(),minlength=8) for j in range(7)] for m in (0,1)])
        frac=raw/raw.sum(2,keepdims=True);broad=np.stack((raw[:,0,0],raw[:,0,2:6].sum(1),raw[:,0,[1,6,7]].sum(1)),axis=1)
        assert (broad.sum(1)==len(ix)*15).all() and (raw[0].sum(1)==raw[1].sum(1)).all()
        ranks=np.maximum.accumulate(matched[:,ix],axis=2).sum(1)
        a,b=set(r[0,first]),set(r[1,first])
        sets=[np.array(sorted(k),int) for k in (a-b,b-a,a&b)]
        assert sum(len(k) for k in sets)==len(a|b)
        outputs.append((ix,first,bg,raw,frac,broad,ranks,sets))
    return g,t,xy,r,protein,values,outputs

def frame(ax):
    for s in ('left','bottom'):ax.spines[s].set_color('#A4B9B7');ax.spines[s].set_linewidth(.45)
    for s in ('right','top'):ax.spines[s].set_visible(False)
    ax.tick_params(axis='both',labelsize=5.,length=1.4,pad=.8,width=.38,colors=SUB)

def scatter_refs(ax,v,sets,t):
    for j,ids in enumerate(sets):
        for isB,col in ((False,OTHER),(True,BLUE)):
            sl=ids[(t[ids]==0)==isB]
            ax.scatter(v[sl,0],v[sl,1],marker=('o','^','D')[j],s=(10.2,11.8,10.2)[j],
                fc=col,ec='white',lw=.27,zorder=4+j,alpha=.92)

def smooth_bins(h):
    k=np.array([1.,4.,6.,4.,1.])/16.
    return np.apply_along_axis(lambda a:np.convolve(a,k,'same'),1,
           np.apply_along_axis(lambda a:np.convolve(a,k,'same'),0,h))
