from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"
LIM=0.355
QCOL=['#087B74', '#42739C', '#8B6583', '#BC7E32']
QMARK=['o', '^', 's', 'D']
SLAB=['10X', 'Oetjen A', 'Oetjen P', 'Oetjen U']
SOURCES=['10X', 'Oetjen_A', 'Oetjen_P', 'Oetjen_U']
DS=['data2', 'ATAC_RNA', 'TI_real', 'Human_Mouse_Lung']
NAMES=['Simulation (data2)', 'RNA–ATAC', 'Mouse gastrulation', 'Human–mouse lung']
def quadrant(x,y):
    return np.select([(x<0)&(y>0),(x>0)&(y>0),(x<0)&(y<0),(x>0)&(y<0)],[0,1,2,3],default=-1).astype(int)
def immune():
    with np.load(DATA/"immune_projection.npz",allow_pickle=False) as archive:
        groups = {(group, arm): pd.DataFrame(archive[f"group{group}_{arm}"], columns=["pc1","pc2","e1"])
                  for group in (0,1) for arm in "ABC"}
        return SimpleNamespace(f=groups, pc=archive["pc"], all=archive["all"], idx=archive["idx"])


def dataset():
    with np.load(DATA/"plasma_paired.npz",allow_pickle=False) as archive:
        x,y,u,v,source = (archive[k] for k in ("x","y","u","v","source"))
    q,r = quadrant(x,y), quadrant(u,v)
    assert (len(x),np.sum((q==0)&(r==0))) == (129,58)
    return x,y,u,v,q,r,source,np.arange(len(x))


def archives():
    datasets=[]
    for ds in DS:
        with np.load(DATA/(ds+".npz"),allow_pickle=False) as archive:
            item = SimpleNamespace(**dict(archive), ds=ds)
        item.idx = (item.native,item.rescored)
        item.matches = [item.labels[ids]==item.labels[:,None] for ids in item.idx]
        item.count = np.array([matches.sum(axis=1) for matches in item.matches])
        item.ret = np.array([np.intersect1d(a,b,assume_unique=True).size for a,b in zip(*item.idx)])
        err = ((item.count-item.count.mean(axis=1,keepdims=True))**2).sum(axis=0)
        item.q = np.lexsort((item.tie_order,err))[0]
        assert item.native.shape == item.rescored.shape == (2000,30)
        datasets.append(item)
    return datasets
