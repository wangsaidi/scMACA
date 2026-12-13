"""Local replay benchmark. Use --tenx with the three public archives or --cl with the original CSVs."""
from pathlib import Path
import argparse, os, sys, csv, hashlib, time, json, statistics as st, subprocess, platform
from copy import deepcopy
from unittest.mock import patch
from tempfile import TemporaryDirectory
from importlib.metadata import version
from collections import defaultdict

def digest(p):
    with p.open("rb") as fp: return hashlib.file_digest(fp, "sha256").hexdigest()

def prepare(src, work):
    import numpy as np
    groups = defaultdict(list)
    with (src/"metadata.csv").open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f): groups[r['batch']].append(r['cell'])
    take = {c: k for k,ids in groups.items() for c in sorted(ids,key=lambda c:hashlib.sha256(c.encode()).digest())[:200]}
    rows, cells = [], []
    with (src/"counts.csv").open('rb') as f:
        genes = next(csv.reader([f.readline().decode("utf-8-sig").strip()]))[1:]
        for line in f:
            name, values = line.split(b',',1)
            name = name.decode().strip('"')
            if name in take:
                cells.append(name)
                rows.append(np.fromstring(values, dtype=np.float64, sep=','))
    assert len(set(cells))==len(take)==600 and len(genes)==32738
    assert all(len(x)==len(genes) for x in rows)
    np.savez(work/"raw.npz",cell=cells, genes=genes, batch=[take[c] for c in cells], x=np.stack(rows))

def worker(arm,work):
    import psutil, numpy as np, pandas as pd
    from threadpoolctl import threadpool_limits
    from scmaca import cli,matching_control,matching
    from scmaca.replay import replay
    with threadpool_limits(limits=1):
        fit = work/'threshold'
        out = work/arm
        t = time.perf_counter()
        if arm=="replay":
            replay(fit,out,False)
        else:
            with np.load(work/"raw.npz",allow_pickle=False) as a:
                x=pd.DataFrame(a["x"],index=a["cell"],columns=a["genes"])
                m=pd.DataFrame({"batch":a["batch"]},index=a["cell"])
            cfg=deepcopy(cli.inherited_config)
            cfg.SEED=1
            out.mkdir()
            if arm=="threshold":
                z,d,arrays=cli.run_scmaca(x,m,cfg,return_diagnostics=True,return_artifacts=True)
                cli.write_json(out/'effective_config.json',cli.public_config(cfg))
                cli.write_json(out/'diagnostics.json',d)
                np.savez_compressed(out/'alignment_components.npz',**arrays)
            else:
                cfg.MATCH_POLICY="threshold_one_to_one"
                # Dispatch the reference one-to-one routine, without editing the source tree.
                with patch.object(matching,"compat_matrix",matching_control.compat_matrix):
                    z,d=cli.run_scmaca(x,m,cfg,return_diagnostics=True)
            z.to_csv(out/'embedding.csv',index_label='cell')
        elapsed=time.perf_counter()-t
        if os.name == "nt": peak=psutil.Process().memory_info().peak_wset
        else:
            import resource
            peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*(1 if sys.platform=="darwin" else 1024)
        rec={"s":elapsed,"peak_MiB":peak/1048576,"embedding_sha256":digest(out/'embedding.csv')}
        if arm=='replay':
            info=json.loads((out/'comparison.json').read_text())
            rec.update(links=info['one_to_one_links'],order=info['batch_order'],cells=info['cells'])
            edges=[(r['node_i'],r['node_j']) for r in csv.DictReader((out/'threshold_edges.csv').open()) if r['selected_one_to_one']=='True']
        else:
            rec.update(links=d['n_compat_edges'],order=d['alignment']['order'],cells=len(z),dims=z.shape[1],nodes=d['n_nodes'])
            edges=[(str(r['node_i']),str(r['node_j'])) for r in d['compatibility_edges']]
        rec['edges']=sorted(edges)
        assert len(edges)==rec['links']
        (out/"stats.json").write_text(json.dumps(rec))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo',type=Path,required=True)
    src=p.add_mutually_exclusive_group()
    src.add_argument('--cl',type=Path)
    src.add_argument('--tenx',type=Path)
    p.add_argument('--arm',choices=['threshold','refit','replay'])
    p.add_argument('--work',type=Path)
    p.add_argument('--out',type=Path,default=Path("build/timing.json"))
    a=p.parse_args()
    for k in ("MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
        os.environ[k]="1"
    sys.path.insert(0,str(a.repo.resolve()/"src"))
    if a.arm:
        return worker(a.arm,a.work)
    if not __debug__:
        p.error("Do not disable validation assertions.")
    if not (a.tenx or a.cl) or a.out.exists():
        p.error("Specify a data source and a fresh output filename.")
    import igraph, leidenalg  # Do not permit clustering fallback.
    from prepare_10x import prepare_10x, check_prepared, ARCHIVES
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=a.out.parent) as temp:
        work=Path(temp)
        if a.tenx:
            prepare_10x(a.tenx,work)
        else:
            prepare(a.cl,work)
        check_prepared(work/"raw.npz")
        def call(arm,number):
            subprocess.run([sys.executable,"-B",str(Path(__file__).resolve()),"--repo",str(a.repo),"--arm",arm,"--work",temp],check=True)
            r=json.loads((work/arm/'stats.json').read_text())
            print(number,arm,r,flush=True)
            if arm!='threshold':
                (work/arm).rename(work/f"{arm}_{number}")
            return r
        native=call("threshold",-1)
        trials=[]
        for i in range(4):
            order=["refit","replay"] if i%2 else ["replay","refit"]
            pair={k:call(k,i) for k in order}
            for key in ['cells','order','edges','embedding_sha256']:
                assert pair['refit'][key]==pair['replay'][key],key
            trials.append(pair)
        results={"threshold":native,"warmup":trials[0],"runs":trials[1:],
            "python":platform.python_version(),"system":platform.platform(),"cpu":platform.processor(),
            "packages":{k:version(k) for k in ('numpy','pandas','scipy','scikit-learn','igraph','leidenalg','psutil')},
            "code_sha256":{f.name:digest(f) for f in sorted((a.repo/'src/scmaca').glob('*.py'))},
            "input_sha256":ARCHIVES if a.tenx else {f:digest(a.cl/f) for f in ('counts.csv','metadata.csv')},
            "median":{k:{f:st.median(x[k][f] for x in trials[1:]) for f in ['s','peak_MiB']} for k in order}}
        assert len({x['refit']['embedding_sha256'] for x in trials})==1
        a.out.write_text(json.dumps(results,indent=2))
        print(results["median"])

if __name__=="__main__":
    main()
