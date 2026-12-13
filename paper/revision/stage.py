"""Convert study-native RNA and protein archives to the portable replay format."""
import argparse
import csv
from pathlib import Path
import hashlib
import json
import sys
import shutil
import pandas as pd
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"src"))
from scmaca.cli import public_config, inherited_config, write_json


def sha(path):
    with path.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def normalize(raw, cols):
    assert raw.dtype.kind in "ui" and raw.min()>=0
    x=raw.astype(np.float64)
    return np.log1p(x[:,cols]/np.exp(np.log1p(x).mean(1,keepdims=True)))

def lawlor(src):
    manifest=json.loads((src/"manifest.json").read_bytes())["outputs_sha256"]
    for k in ("adt_raw.csv","adt_panel.csv","evaluation_metadata.csv","cells.tsv"):
        assert sha(src/k)==manifest[k]
    ids=(src/"cells.tsv").read_text().splitlines()
    whole=pd.read_csv(src/"evaluation_metadata.csv",index_col=0)
    assert whole.index.tolist()==ids and len(ids)==16382
    whole["run"]=whole.batch.str.split("-").str[0]
    whole["donor"]=whole.donor.map({d:f"donor_{i:02}" for i,d in enumerate(sorted(whole.donor.unique()),1)})
    t=whole[whole.cell_type.isin(("CD4T_Mem","CD4T_Naive","CD8T_Mem","CD8T_Naive"))]
    strata=t.groupby(["donor","run","condition"]).size().unstack(fill_value=0).min(axis=1)>=5
    assert strata.sum()==95
    t=t[t.set_index(["donor","run"]).index.isin(strata.index[strata])]
    m=t[["donor","run","condition"]].copy().rename_axis("cell_id").reset_index()
    assert m.groupby("condition").size().to_dict()==dict(Baseline=3643,CD3_CD28=4575,LPS=3913)
    panel=pd.read_csv(src/"adt_panel.csv")
    probes=panel.loc[panel.measurement,"feature"].tolist()
    assert len(probes)==39
    with (src/"adt_raw.csv").open(encoding="utf-8-sig",newline="") as f:
        lines=csv.reader(f)
        idx=pd.Index(next(lines)[1:])
        records={row[0]:np.array(row[1:],np.int64) for row in lines}
    assert idx.is_unique and set(idx)==set(ids) and list(records)==panel.feature.tolist()
    raw=np.column_stack([records[k] for k in probes])[idx.get_indexer(m.cell_id)]
    columns=[probes.index(k) for k in ("CD45RA-TCAATCCTTCCGCTT","CD197_CCR7-AGTTCAGTCAACCGA")]
    return m,normalize(raw,columns),ids

def vallet(src,results):
    m=pd.read_csv(src/"SAMPLED_CELLS.csv").query("retained").reset_index(drop=True)
    m["run"]=m["sample"]
    m["donor"]=m.run.str[:-1]
    m["condition"]=m.run.str[-1]
    assert m.groupby("condition").size().to_dict()==dict(N=4980,D=4757)
    assert m.run.nunique()==20 and m.groupby("donor").run.nunique().eq(2).all()
    y=np.full((len(m),2),np.nan)
    probes=None
    for name,g in m.groupby("run"):
        f=results/f"{name}.npz"
        assert sha(f)==json.loads(f.with_suffix(".json").read_bytes())["result_sha256"]
        with np.load(f,allow_pickle=False) as z:
            rows=g.source_row.to_numpy()
            np.testing.assert_array_equal(z["barcodes"][rows],g.cell_id)
            if probes is None:
                probes=z["probe_ids"].tolist()
            assert z["probe_ids"].tolist()==probes and len(probes)==24
            v=normalize(z["antibody_umis"][rows],[probes.index(k) for k in ["CD45RA","CCR7","CD25"]])
            np.testing.assert_allclose(v[:,2],z["cd25"][rows],atol=3e-14,rtol=0)
            y[g.index]=v[:,:2]
    return m,y,m.fit_id.tolist()


def stage(a):
    a.out.mkdir(parents=True, exist_ok=False)
    for seed in [1,18]:
        for study in ["lawlor","vallet"]:
            dest = a.out/study/f"seed{seed}"
            dest.mkdir(parents=True)
            if study=="lawlor":
                m, y, ids = lawlor(a.lawlor_panel)
                native = a.lawlor_fits/f"scmaca_original_full__seed{seed}/native_worker_output"
                for item in ["effective_config.json","diagnostics.json","embedding.csv","alignment_components.npz"]:
                    shutil.copyfile(native/item,dest/item)
                pooled = a.lawlor_fits/f"pca_global__seed{seed}"
                with np.load(pooled/"input_axis_state.npz",allow_pickle=False) as x:
                    np.testing.assert_array_equal(ids,x["cell_ids"])
                z = np.load(pooled/"embedding.npy",allow_pickle=False)
            else:
                native = a.vallet_fits/f"seed{seed}"
                m, y, ids = vallet(native,a.vallet_panel)
                cfg = public_config(inherited_config)
                cfg["SEED"] = seed
                write_json(dest/"effective_config.json",cfg)
                d=json.loads((native/"NATIVE_DIAGNOSTICS.json").read_bytes())["full"]
                write_json(dest/"diagnostics.json",d)
                with np.load(native/"coordinates.npz",allow_pickle=False) as x:
                    np.testing.assert_array_equal(ids,x["fit_ids"])
                    np.savez(dest/"alignment_components.npz",cell_ids=ids,shared_pca=x["shared_pca"])
                    pd.DataFrame(x["full"],index=ids).to_csv(dest/"embedding.csv",index_label="cell")
                    z=x["pooled_pca"]
                m["cell_id"] = ids
            m=m[["cell_id","donor","run","condition"]].copy()
            m[["CD45RA","CCR7"]] = y
            m.to_csv(dest/"proteins.csv",index=False)
            np.savez(dest/"pooled.npz",cell_ids=ids,pooled_pca=z)
            write_json(dest/"hashes.json",{p.name:sha(p) for p in dest.iterdir()})


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Validation requires assertions.")
    parser=argparse.ArgumentParser(description=__doc__)
    for flag in ["--lawlor-fits","--lawlor-panel","--vallet-fits","--vallet-panel","--out"]:
        parser.add_argument(flag,type=Path,required=True)
    stage(parser.parse_args())
