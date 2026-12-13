"""Fixed-coverage partner comparison on saved scMACA fits and paired protein measurements."""
import argparse
import hashlib
from itertools import combinations
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from threadpoolctl import threadpool_limits

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"src"))
from scmaca.anchor import anchor_align
from scmaca.cli import decode
from scmaca.matching import connected_components
from scmaca.matching_control import compat_matrix

SEEDS=[1,18]
ARMS=["M0","M1","M2","M3","M4"]
CONTRASTS=[("M3","M2"),("M4","M2"),("M4","M3"),("M4","M0"),("M4","M1")]
MARKERS=["CD45RA","CCR7"]
CONDITIONS={"lawlor":["Baseline","CD3_CD28","LPS"],"vallet":["N","D"]}

def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def coverage(single, full, b):
    """Induce the full graph on the M2 endpoints of each unordered batch pair."""
    restricted = np.zeros_like(single)
    expanded = 0
    for a, z in combinations(np.unique(b), 2):
        rows, cols = np.flatnonzero(b==a), np.flatnonzero(b==z)
        ix = np.ix_(rows, cols)
        s = single[ix]
        assert s.sum(0).max()<=1 and s.sum(1).max()<=1
        t = full[ix] & s.any(1)[:,None] & s.any(0)[None,:]
        for axis in (0,1):
            np.testing.assert_array_equal(s.any(axis),t.any(axis))
        restricted[ix] = t
        restricted[np.ix_(cols,rows)] = t.T
        expanded += int(t.sum()>s.sum())
    assert (single <= restricted).all() and (restricted <= full).all()
    return restricted, expanded


def replay(fit, cohort, seed):
    required = {"alignment_components.npz","diagnostics.json","embedding.csv",
                "effective_config.json","pooled.npz","proteins.csv"}
    pins = json.loads((fit/"hashes.json").read_bytes())
    for name in required:
        if sha(fit/name) != pins[name]:
            raise ValueError(f"Input checksum mismatch for {name}")
    cfg = SimpleNamespace(**decode(json.loads((fit / "effective_config.json").read_bytes())))
    diagnostics = json.loads((fit / "diagnostics.json").read_bytes())
    if diagnostics["matching_policy"] != "threshold":
        raise ValueError("The starting fit must use the multiple-partner threshold policy.")
    with np.load(fit / "alignment_components.npz", allow_pickle=False) as arrays:
        shared = arrays["shared_pca"]
        cell_ids = arrays["cell_ids"].astype(str)
    assignments = diagnostics["cell_assignments"]
    np.testing.assert_array_equal(cell_ids, [str(r["cell_id"]) for r in assignments])
    cell_batch = np.array([diagnostics["batch_name_to_index"][r["batch"]] for r in assignments])
    cell_node = np.array([r["node"] for r in assignments], dtype=int)
    confident = np.array([r["anchor_confident"] for r in assignments], dtype=bool)
    nodes = sorted(diagnostics["nodes"], key=lambda r: r["node"])
    np.testing.assert_array_equal([r["node"] for r in nodes], np.arange(len(nodes)))
    node_batch = np.array([r["batch_index"] for r in nodes])
    np.testing.assert_array_equal(node_batch[cell_node], cell_batch)
    weights = np.full((len(nodes), len(nodes)), -np.inf)
    recorded = np.zeros(weights.shape, dtype=bool)
    for pair in diagnostics["candidate_pairs"]:
        i, j = pair["node_i"], pair["node_j"]
        weights[i, j] = weights[j, i] = decode(pair["similarity"])
        recorded[i, j] = recorded[j, i] = pair["accepted"]
    cfg.MATCH_POLICY = "threshold"
    np.testing.assert_array_equal(compat_matrix(weights, node_batch, cfg), recorded)
    cfg.BATCH_ORDER_OVERRIDE = diagnostics["alignment"]["order"]
    cfg.MATCH_POLICY = "threshold_one_to_one"
    selected = compat_matrix(weights, node_batch, cfg)
    assert cfg.SEED == seed and cfg.ANCHOR_ROUNDS == 2 and cfg.INTEGRATE_MODE == "centroid_mnn"
    assert cfg.SIM_CUTOFF==0.30 and cfg.SIM_REL==0.60
    restricted, expanded = coverage(selected, recorded, node_batch)
    graphs = dict(M2=selected,M3=restricted,M4=recorded)
    counts = {name:int(g.sum()//2) for name,g in graphs.items()}
    record = dict(cohort=cohort,seed=seed,**counts,extra_edges=counts["M3"]-counts["M2"],
                  pairs_with_extra=expanded)
    print(record, flush=True)
    with np.load(fit/"pooled.npz",allow_pickle=False) as arrays:
        np.testing.assert_array_equal(arrays["cell_ids"],cell_ids)
        coords = {"M0":shared,"M1":arrays["pooled_pca"]}
    reference = pd.read_csv(fit/"embedding.csv",index_col=0,float_precision="round_trip")
    np.testing.assert_array_equal(reference.index.astype(str),cell_ids)
    cfg.MATCH_POLICY = "threshold"
    for arm, graph in graphs.items():
        groups, _ = connected_components(graph)
        coords[arm], details = anchor_align(
            shared.copy(),cell_batch,cell_node,graph,groups,confident,
            len(np.unique(cell_batch)),cfg,verbose=False,return_diagnostics=True)
        assert details["order"]==cfg.BATCH_ORDER_OVERRIDE
    np.testing.assert_allclose(coords["M4"],reference.to_numpy(),rtol=0,atol=1e-10)
    return record, cell_ids, coords


def score(fit, cohort, seed, ids, coords):
    m=pd.read_csv(fit/"proteins.csv",dtype={k:str for k in ["cell_id","donor","run","condition"]},
                  float_precision="round_trip")
    assert m.notna().all().all() and m.cell_id.is_unique and m.donor.nunique()==10
    assert m.groupby("condition").size().to_dict()==(
        dict(Baseline=3643,CD3_CD28=4575,LPS=3913) if cohort=="lawlor" else dict(N=4980,D=4757))
    n=len(m)
    y=m[MARKERS].to_numpy(float)
    index=pd.Index(ids)
    take=index.get_indexer(m.cell_id)
    assert index.is_unique and take.min()>=0 and np.isfinite(y).all()
    emb=[np.ascontiguousarray(coords[k][take],dtype=np.float64) for k in ARMS]
    assert all(z.shape==(n,50) and np.isfinite(z).all() for z in emb)
    donor,run,cond=[m[k].to_numpy(str) for k in ("donor","run","condition")]
    scale=np.full_like(y,np.nan)
    pred=np.full((n,5,2),np.nan)
    poolsize=np.zeros(n,dtype=np.int32)
    groups=[]
    for (d,r,c),idx in m.groupby(["donor","run","condition"]).indices.items():
        refs=np.flatnonzero((donor!=d)&(run!=r)&(cond==c))
        assert len(refs)>=30
        poolsize[idx]=len(refs)
        scale[idx]=y[refs].std(axis=0,ddof=0)
        groups.append((idx,refs))
    assert (scale>0).all() and (poolsize>=30).all()
    saved={}
    changes=[]
    for a,(arm,z) in enumerate(zip(ARMS,emb)):
        lists=[None]*n
        for query,refs in groups:
            coord=z[refs]
            for j in range(0,len(query),96):
                q=query[j:j+96]
                dist=cdist(z[q],coord,metric="euclidean")
                cutoff=np.partition(dist,29,axis=1)[:,29]+64*np.finfo(float).eps*dist.max(1)
                rows,col=np.nonzero(dist<=cutoff[:,None])
                lengths=np.bincount(rows,minlength=len(q))
                assert lengths.min()>=30
                seg=np.r_[0,np.cumsum(lengths)[:-1]]
                sel=refs[col].astype(np.int32)
                pred[q,a]=np.add.reduceat(y[sel],seg,axis=0)/lengths[:,None]
                for i,v in zip(q,np.split(sel,seg[1:])):
                    lists[i]=v
        sizes=np.array([len(x) for x in lists])
        idx=np.concatenate(lists)
        indptr=np.r_[0,sizes.cumsum(dtype=np.int64)]
        q=np.repeat(np.arange(n),sizes)
        assert (donor[q]!=donor[idx]).all() and (run[q]!=run[idx]).all() and (cond[q]==cond[idx]).all()
        saved[arm+"_indices"],saved[arm+"_indptr"]=idx,indptr
    assert np.isfinite(pred).all()
    for arm,base in CONTRASTS:
        i,j=ARMS.index(arm),ARMS.index(base)
        changed=np.any(emb[i]!=emb[j],axis=1)
        def same(k):
            pa,pb=saved[arm+"_indptr"],saved[base+"_indptr"]
            return np.array_equal(saved[arm+"_indices"][pa[k]:pa[k+1]],saved[base+"_indices"][pb[k]:pb[k+1]])
        different=np.array([not same(k) for k in range(n)])
        for c in CONDITIONS[cohort]:
            mask=(cond==c)
            changes.append(dict(cohort=cohort,seed=seed,condition=c,arm=arm,base=base,cells=int(mask.sum()),
                different_coordinates=int(changed[mask].sum()),different_neighbours=int(different[mask].sum()),
                different_predictions=int((np.abs(pred[mask,i]-pred[mask,j]).max(1)>1e-12).sum())))
    loss=np.abs(pred-y[:,None,:])/scale[:,None,:]
    frames=[]
    for i,arm in enumerate(ARMS):
        frame=m[["donor","run","condition"]].assign(cohort=cohort,seed=seed,arm=arm,
                CD45RA=loss[:,i,0],CCR7=loss[:,i,1])
        frames.append(frame)
    return pd.concat(frames,ignore_index=True), changes, m


def save(data,name):
    data.to_csv(OUT/(name+".csv"),index=False,float_format="%.17g",lineterminator="\n")


def get_tables(src):
    frames, movement, edges = [], [], []
    for cohort in CONDITIONS:
        previous=None
        for seed in SEEDS:
            fit=src/cohort/f"seed{seed}"
            counts, ids, coords = replay(fit,cohort,seed)
            frame, changes, metadata = score(fit,cohort,seed,ids,coords)
            if previous is not None:
                pd.testing.assert_frame_equal(previous,metadata,check_exact=True)
            previous=metadata
            frames.append(frame)
            edges.append(counts)
            movement.extend(changes)
    data = pd.concat(frames,ignore_index=True)
    assert len(data)==218680 and data.notna().all().all()
    keys=["cohort","seed","condition","donor"]
    runs=data.groupby(keys+["run","arm"],as_index=False).agg(
        cells=("CD45RA","size"),CD45RA=("CD45RA","mean"),CCR7=("CCR7","mean"))
    runs["Joint"]=(runs.CD45RA+runs.CCR7)/2
    donor=runs.groupby(keys+["arm"],as_index=False).agg(
        cells=("cells","sum"),runs=("cells","size"),CD45RA=("CD45RA","mean"),
        CCR7=("CCR7","mean"),Joint=("Joint","mean"))
    assert len(runs)==3050 and len(donor)==500 and donor.groupby(["cohort","seed","condition","arm"]).size().eq(10).all()
    save(runs.drop(columns="Joint"),"run_means")
    save(donor,"donors")
    save(pd.DataFrame(movement),"changes")
    save(pd.DataFrame(edges),"graphs")
    return donor

def summarize(donor):
    keys=["cohort","condition","donor","arm"]
    seedavg=donor.groupby(keys,as_index=False)[MARKERS+["Joint"]].mean().assign(seed="Mean")
    d=pd.concat([donor,seedavg],ignore_index=True)
    draws=np.random.default_rng(20261212).integers(0,10,size=(10000,10))
    metrics=[]; contrasts=[]; paired=[]
    for c,conditions in CONDITIONS.items():
        for cond in conditions:
            for s in [1,18,"Mean"]:
                x=d[(d.cohort==c)&(d.condition==cond)&(d.seed==s)]
                assert len(x)==50
                for metric in ["Joint"]+MARKERS:
                    tab=x.pivot(index="donor",columns="arm",values=metric).loc[:,ARMS].sort_index()
                    assert len(tab)==10 and tab.notna().all().all()
                    info=dict(cohort=c,condition=cond,seed=s,metric=metric)
                    metrics.append(dict(**info,**tab.mean().to_dict()))
                    for a,b in CONTRASTS:
                        delta=(tab[a]-tab[b]).to_numpy()
                        left=(delta.sum()-delta)/9
                        lo,hi=np.percentile(delta[draws].mean(axis=1),[2.5,97.5])
                        cmp=dict(**info,arm=a,base=b)
                        contrasts.append(dict(**cmp,error=tab[a].mean(),ref_error=tab[b].mean(),
                            delta=delta.mean(),percent=100*delta.mean()/tab[b].mean(),lo=lo,hi=hi,
                            wins=(delta < -1e-12).sum(),ties=(abs(delta)<=1e-12).sum(),losses=(delta>1e-12).sum(),
                            loo_min=left.min(),loo_max=left.max()))
                        for j,k in enumerate(tab.index):
                            paired.append(dict(**cmp,donor=k,error=tab.at[k,a],ref_error=tab.at[k,b],delta=delta[j],mean_without=left[j]))
    save(pd.DataFrame(metrics),"arm_means")
    save(pd.DataFrame(paired),"paired_differences")
    x=pd.DataFrame(contrasts)
    save(x,"contrasts")
    primary=x[x.condition.isin(["N","Baseline"])&(x.metric=="Joint")]
    save(primary,"basal_joint")
    print(primary.query("base=='M2'")[["cohort","seed","arm","delta","lo","hi","wins","ties","losses","loo_min","loo_max"]].to_string(index=False))
    print(pd.DataFrame(metrics).query("seed=='Mean' and metric=='Joint'").to_string(index=False))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Validation requires assertions.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    OUT=args.out
    OUT.mkdir(exist_ok=False,parents=True)
    with threadpool_limits(limits=1):
        summarize(get_tables(args.inputs))
