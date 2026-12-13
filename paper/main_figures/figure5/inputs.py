from pathlib import Path
from types import SimpleNamespace
import numpy as np
from style import TEAL, PLUM, INK
DATA = Path(__file__).resolve().parent/'data'
CASES=['GG', 'CG', 'GC', 'CC']
COL=['#0B6A65', '#AC693B', '#83628B', '#50779C']
MK=['o', '^', 's', 'D']
ARM=['Unstimulated', 'Stimulated']
ARM_COL=['#007C75', '#89536F']
SYMBOL=['o', '^']
COLOURS=['#A16D35', '#6F8093', '#8C6289', '#007C75']
NAMES=['Pooled PCA', 'Input PCs', 'Centroid', 'Full scMACA']
SEEDS=[1, 18]
def label(f,x,y,s,sz=6.4,c=INK,bold=False,ha="left"):
    f.text(x/180,1-y/(f.get_figheight()*25.4),s,fontsize=sz,color=c,ha=ha,va="center",weight="bold" if bold else "normal")

def axis(f,x,y,w,h):
    H=f.get_figheight()*25.4
    return f.add_axes([x/180,1-(y+h)/H,w/180,h/H])
def read(name):
    with np.load(DATA / name, allow_pickle=False) as archive:
        return dict(archive)


def Measurements():
    return SimpleNamespace(**read("distributions.npz"))


def Data():
    return SimpleNamespace(**read("preprocessing.npz"))


def trace():
    data = SimpleNamespace(**read("neighbour_trace.npz"))
    data.y = np.full(len(data.pc), np.nan)
    data.y[data.protein_rows] = data.CD25
    data.references = [data.control_refs, data.stim_refs]
    assert data.pc.shape == (9737, 2)
    for i, neighbours in enumerate(data.references):
        assert not np.any(data.donor[neighbours] == data.donor[data.q[i]])
        np.testing.assert_allclose(data.y[neighbours].mean(), data.transfer[i], atol=1e-12)
    return data


def donor_induction():
    return read("donor_induction.npz")
