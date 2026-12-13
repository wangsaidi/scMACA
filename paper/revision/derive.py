"""Recompute S7/S8 and check the reported simulation settings against the archived runs."""
from __future__ import annotations
import csv
import gzip
import json
from statistics import mean
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import numpy as np

HERE = Path(__file__).resolve().parent
RANKS = 'table_review_20261208/source/Figure_4_all_nucleus_ranks.csv.gz'
REPORT = 'partner_effect_20261212/report/'
BUNDLE = 'final30_clean_generation_bundle_stage_20261108_v1/scMACA_Final30_Generation_Replay.zip'
PROTOCOL = 'noise_dimension_factorial_design_stage_20261115_v1/PROTOCOL.json'
RECEIPT = 'noise_dimension_factorial_execution_stage_20261122_v1/ACTUAL_COMPLETION.json'
METHODS = {'scMACA_full': 'scMACA, full', 'scMACA_centroid': 'scMACA, centroid only', 'shared_PCA': 'Shared PCA',
           'pooled_PCA': 'Pooled PCA', 'batch_mean': 'Assay-mean centring', 'harmony': 'Harmony',
           'scanorama': 'Scanorama', 'Seurat_CCA': 'Seurat CCA'}
DIRS = ['RNA_to_ATAC', 'ATAC_to_RNA']
SEEDS = ['1','18']
ARMS = ['M2','M3','M4']

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def records(p):
    with p.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))

def save_csv(path,rows):
    with path.open('w',encoding='utf8',newline='') as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

def bcell(p,od):
    assert digest(p)=='9b5db4d72990e7db7755723ffbddc2243cdc86051c3f4a618419093df8310f0c'
    z = defaultdict(dict)
    with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f):
            k = (row['method'],row['direction'],row['seed'])
            assert k[0] in METHODS and k[1] in DIRS and k[2] in SEEDS
            g = z[k]
            s = row['cell_id']
            assert s not in g
            is_b = row['is_B']=='True'
            n = int(row['B_in_top15']) if is_b else None
            pair = float(row['true_pair_rank'])<=15
            assert pair == (row['top15']=='True')
            if is_b:
                assert n==int(row['B_rank_mask']).bit_count() and 0<=n<=15
            g[s]=(row['donor'],n,pair)
    assert len(z)==32
    ref=z['scMACA_full','RNA_to_ATAC','1']
    refkeys={(s,d,n is not None) for s,(d,n,t) in ref.items()}
    result, raw = [], []
    for method,name in METHODS.items():
        methods = []
        for direction in DIRS:
            for seed in SEEDS:
                group=z[method,direction,seed]
                assert len(group)==5049 and {(s,d,n is not None) for s,(d,n,t) in group.items()}==refkeys
                donors = defaultdict(list)
                for donor,n,pair in group.values():
                    if n is not None: donors[donor].append((n,pair))
                assert len(donors)==10 and sum(map(len,donors.values()))==693
                complete=joint=0
                joint_rates=[]
                for donor,events in sorted(donors.items()):
                    a=sum(n==15 for n,t in events)
                    b=sum(n==15 and not t for n,t in events)
                    assert 0<=b<=a<=len(events)
                    complete+=a
                    joint+=b
                    joint_rates.append(b/len(events))
                    raw.append(dict(method=method,direction=direction,seed=seed,donor=donor,n=len(events),B15=a,B15_no_partner=b,proportion=b/len(events)))
                assert complete > 0
                methods.append(dict(B15=complete,no_partner=joint,conditional=joint/complete,donor_rate=mean(joint_rates)))
        result.append(dict(method=name,rows=methods))
    assert result[0]['rows']==result[1]['rows']==result[2]['rows']
    save_csv(od/'S7_by_donor.csv',raw)
    return result

def partner(report,od):
    data=records(report/'donors.csv')
    checks=records(report/'basal_joint.csv')
    graphs=records(report/'graphs.csv')
    main,contrasts = [],[]
    n_combined=[]
    for cohort,condition,n in [('lawlor','Baseline',3643),('vallet','N',4980)]:
        rows=[r for r in data if r['cohort']==cohort and r['condition']==condition and r['arm'] in ARMS]
        values={(r['arm'],r['seed'],r['donor']):r for r in rows}
        donors=sorted({r['donor'] for r in rows})
        assert len(donors)==10 and len(rows)==len(values)==60
        for d in donors:
            assert len({(r['cells'],r['runs']) for r in rows if r['donor']==d})==1
        assert sum(int(values['M2','1',d]['cells']) for d in donors)==n
        for r in rows:
            assert abs((float(r['CD45RA'])+float(r['CCR7']))/2-float(r['Joint']))<1e-12
        idx=np.random.default_rng(20261212).integers(0,10,size=(10000,10))
        for seed in [*SEEDS,'Mean']:
            use=SEEDS if seed=='Mean' else [seed]
            a={arm:np.array([mean(float(values[arm,s,d]['Joint']) for s in use) for d in donors]) for arm in ARMS}
            main.append([cohort.capitalize(),seed,*[float(a[arm].mean()) for arm in ARMS],n])
            for arm in ['M3','M4']:
                dif=a[arm]-a['M2']
                m=float(dif.mean())
                lo,hi=[float(v) for v in np.quantile(dif[idx].mean(axis=1),[.025,.975])]
                wins=int(np.sum(dif< -1e-12))
                check,=[r for r in checks if (r['cohort'],r['condition'],r['seed'],r['arm'],r['base'],r['metric'])==(cohort,condition,seed,arm,'M2','Joint')]
                assert np.allclose([m,lo,hi],[float(check[k]) for k in ('delta','lo','hi')],atol=1e-12,rtol=0)
                assert wins==int(check['wins'])
                contrasts.append([cohort.capitalize(),arm,seed,m,lo,hi,wins])
                for d,v in zip(donors,dif):
                    n_combined.append(dict(cohort=cohort,condition=condition,seed=seed,donor=d,first=arm,comparator='M2',delta=float(v)))
    assert len(graphs)==4 and all(int(g['M2'])<int(g['M3'])<int(g['M4']) for g in graphs)
    save_csv(od/'S8_by_donor.csv',n_combined)
    return dict(arms=main,contrasts=contrasts,links=[[r['cohort'].capitalize(),int(r['seed']),*[int(r[a]) for a in ARMS],int(r['pairs_with_extra'])] for r in graphs])

def parameters(base):
    families=['partial_overlap','opposing_shift','branch_missing']
    with ZipFile(base/BUNDLE) as z:
        seeds=json.loads(z.read('EXPECTED_OUTPUTS.json'))['cases']
        plan=json.loads(z.read('source/STUDY_PLAN_CANDIDATE_V3.json'))
        generator=z.read('source/simulate_transcriptome.py').decode()
    assert all(v in generator for v in ['"nb_dispersion_theta": 4.0','"library_size_log_sd": 0.35','"gene_loading_sd": 0.22',
        '"technical_gene_loading_sd": 0.18','"marker_effect_log_scale": 0.55','MARKERS_PER_BLOCK = 292','LATENT_DIM = 4','"gene_intercept_mean": -0.35','"gene_intercept_sd": 0.35'])
    assert plan['method_seeds']==[1,18] and plan['inference']['bootstrap_draws']==2000
    noise=json.loads((base/PROTOCOL).read_bytes())
    receipt=json.loads((base/RECEIPT).read_bytes())
    assert receipt['generation_completed_n']==30 and receipt['fit_completed_n']==360 and receipt['failed_or_unavailable_n']==0
    assert receipt['protocol']['sha256']==digest(base/PROTOCOL)
    assert noise['generation']['theta_levels']==[1,4,16]
    assert noise['generation']['stream_tags']=={'calibration':101, 'theta4':102, 'theta16':103, 'theta1':104}
    assert noise['methods']['harmony']['method_seeds']==[1,18] and noise['pca']['input_widths']==[10,50]
    stats=[]
    for fam,formal,additional in zip(families,[1001,2001,3001],[52001,51001,53001]):
        grp=sorted(x['identity']['actual_generator_seed'] for x in seeds if x['identity']['family']==fam)
        new=noise['families'][fam]['base_seeds']
        assert grp==list(range(formal,formal+10)) and new==list(range(additional,additional+10))
        stats.append([fam,f'{min(grp)}–{max(grp)}',f'{min(new):,}–{max(new):,}'])
    return stats
