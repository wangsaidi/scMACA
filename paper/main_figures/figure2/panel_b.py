"""Matched cell-line neighbourhood maps and directional concordance bands."""
from pathlib import Path
import csv
import numpy as np
from matplotlib.path import Path as MPath
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import PathPatch, Rectangle

HERE = Path(__file__).resolve().parent
W, H = 180., 69.
CENTRES = (32., 51., 70., 89., 108., 127., 147., 166.)
KEYS = ('scmaca_original_raw_full', 'harmony', 'scanorama_NEW_main14_common_gene',
        'clustermnn_native_counts', 'r_fastmnn_native', 'seurat_cca', 'pca_global_reference')
NAMES = ('scMACA full', 'Harmony (Py)', 'Scanorama', 'ClusterMNN', 'fastMNN', 'Seurat CCA',
         'Global PCA')
CLS = ('293T', 'Jurkat')
TOTALS = (1540, 1694)
INK, MUTE, GRID = '#21363C', '#506469', '#CCD8D7'
DARK = ('#117973', '#7A5C83')
LIGHT = ('#82BBB6', '#C1A8C7')
ERROR = ('#D59355', '#A65C2C')
CMAP = LinearSegmentedColormap.from_list('reference_293T',['#79588F','#F9F5EA','#007A73'])

def data():
    src=HERE/'data'
    with (src/'b_fused_counts.csv').open(encoding='utf8',newline='') as fh:
        parsed=list(csv.DictReader(fh))
    vals={(r['method'],r['genotype']):tuple(int(r[k]) for k in ('unanimous_correct','split_correct','discordant')) for r in parsed}
    assert len(vals)==len(parsed)==14
    with np.load(src/'ab_source.npz') as ab,np.load(src/'genotype_audit.npz') as au:
        xy=ab['b_xy'];maps=ab['b_share'];codes=au['snv_code'];node=ab['a_node']
        assert list(ab['b_workflow'])==list(KEYS[:6]) and xy.shape==(3388,2)
        assert np.bincount(codes).tolist()==[1540,1694,52,102]
        n19=(codes==0)&(node==19)
        assert int(n19.sum())==int((node==19).sum())==92
        focus=[]
        for i,key in enumerate(KEYS):
            v=au[key+'__1']
            if i<6:assert np.array_equal(v,maps[i])
            focus.append(int(np.sum(v[n19]>.5)))
            for g,c in enumerate(CLS):
                vals_g=v[codes==g] if g==0 else 1-v[codes==g]
                votes=np.rint(15*vals_g).astype(int)
                assert np.allclose(vals_g,votes/15,atol=1e-6,rtol=0)
                assert tuple(map(int,[sum(votes==15),sum((votes>=8)&(votes<15)),sum(votes<8)]))==vals[key,c]
                assert sum(vals[key,c])==TOTALS[g]
        assert focus==[92,92,92,91,73,92,92]
    return xy,maps,vals,focus

def input_control():
    """Seed-1 votes in the same PCs used to start scMACA (before alignment)."""
    with (HERE/'data/matching_rule_genotype.csv').open(encoding='utf-8-sig',newline='') as fh:
        rows={(r['seed'],r['arm'],r['group']):r for r in csv.DictReader(fh)}
    focus=rows['1','no_link','seed1_N19_293T']
    assert int(focus['majority_correct'])==int(focus['queries'])==92
    counts = {}
    for g, name in enumerate(CLS):
        d = rows['1', 'no_link', name]
        n = int(d['queries'])
        unanimous, correct = int(d['unanimous_correct']), int(d['majority_correct'])
        assert n == TOTALS[g] and int(d['majority_tied']) == 0
        counts['input_pcs', name] = unanimous, correct - unanimous, n - correct
    all_calls = rows['1', 'no_link', 'single_line_calls']
    total = int(all_calls['queries'])
    assert sum(v[-1] for v in counts.values()) == total - int(all_calls['majority_correct'])
    assert sum(v[0] for v in counts.values()) == int(all_calls['unanimous_correct'])
    for seed in ('1','18'):
        start=rows[seed,'no_link','single_line_calls']
        assert int(start['queries'])==3234 and int(start['vote_positions'])==48510
        for arm in ('threshold','one_to_one'):
            d=rows[seed,arm,'single_line_calls']
            assert int(d['genotype_matched_votes'])==int(d['vote_positions'])==48510
    return counts, int(focus['majority_correct'])

def draw(fig,rect):
    """Draw with matched six-method columns; rect is in figure fractions."""
    xfig,yfig,wfig,hfig=rect
    xy,maps,vals,focus=data()
    before, n19 = input_control()
    vals.update(before)
    order = KEYS[:6] + ('input_pcs', KEYS[-1])
    focus.insert(6, n19)
    errors = [sum(vals[m,g][2] for g in CLS) for m in order[-2:]]
    ax=fig.add_axes(rect); ax.set(xlim=(0,W),ylim=(H,0));ax.axis('off')
    def text(x,y,s,fs=5.65,col=INK,b=False,ha='left'):
        return ax.text(x,y,s,va='center',ha=ha,fontsize=fs,color=col,weight='bold' if b else 'normal')
    def box(x,y,w,h,c):
        if h>0 and w>0: ax.add_patch(Rectangle((x,y),w,h,fc=c,lw=0))
    def line(x,y,X,Y,c=GRID,lw=.46):
        ax.plot([x,X],[y,Y],c=c,lw=lw,solid_capstyle='butt')
    def ribbon(l,r,src,dst,h,c):
        if not h:return
        delta=.44*(r-l)
        p=[(l,src),(l+delta,src),(r-delta,dst),(r,dst),(r,dst+h),
           (r-delta,dst+h),(l+delta,src+h),(l,src+h),(l,src)]
        ax.add_patch(PathPatch(MPath(p,[1,4,4,4,2,4,4,4,79]),fc=c,lw=0))
    text(2.5,2.85,'b',8.5,b=True)
    text(8.4,2.85,'Genotype agreement of cross-library neighbours',7.,b=True)
    total = sum(TOTALS)
    text(177.2,2.85,f'Majority-vote errors     Input PCs  {errors[0]}/{total:,}     Global PCA  {errors[1]}/{total:,}',
         5.75,MUTE,ha='right')
    for i,(x,nm) in enumerate(zip(CENTRES[:6],NAMES[:6])):
        text(x,8.05,nm,5.85,b=(i==0),ha='center')
        side=17.35
        sub=fig.add_axes([xfig+wfig*(x-side/2)/W,yfig+hfig*(1-(8.95+side)/H),wfig*side/W,hfig*side/H])
        sub.set(xlim=(-22.5,24),ylim=(-16.5,30),aspect='equal');sub.axis('off')
        sub.scatter(xy[:,0],xy[:,1],s=.36,c=maps[i],cmap=CMAP,vmin=0,vmax=1,linewidths=0)
    text(3,13.6,'Mixed library',6.1,b=True)
    text(3,17.2,'3,388 cells',5.65)
    text(3,20.55,'Input PC1 and PC2',5.2,MUTE)
    line(137,6.3,137,60.9)
    text(156.5,12.65,'293T neighbour fraction',5.7,MUTE,ha='center')
    for j in range(96):
        box(143.5+j*26/96,15.85,26/96+(.13 if j<95 else 0),1.1,CMAP((j+.5)/96))
    for pos,lab in [(0,'0'),(.5,'0.5'),(1,'1')]:
        x=143.5+26*pos
        line(x,16.95,x,17.5,MUTE,.4);text(x,19.35,lab,6.0,MUTE,ha='center')
    line(2.7,26,177.3,26)
    text(3,28.5,'SNV identity → neighbour majority',6.4,b=True)
    text(130.0,28.5,'Band width ∝ cell count',5.5,MUTE,ha='right')
    for x, name, note in zip(CENTRES[-2:], ('Input PCs', NAMES[-1]), ('Before alignment', 'Uncorrected')):
        text(x,28.5,name,5.85,ha='center',b=True)
        text(x,31.95,note,5.3,MUTE,ha='center')
    for x,cols,label in [(3,DARK,'15/15 agree'),(37.0,LIGHT,'8–14/15 agree'),(75.4,ERROR,'0–7/15 agree')]:
        box(x,31.2,1.7,1.45,cols[0]);box(x+1.7,31.2,1.7,1.45,cols[1])
        text(x+4.65,31.95,label,5.5,MUTE)
    top=34.4;factor=8.8/sum(TOTALS);gap=3.
    source=[top,top+TOTALS[0]*factor+gap]
    text(3,source[0]+TOTALS[0]*factor*.5,'293T  (1,540)',5.8,DARK[0],b=True)
    text(3,source[1]+TOTALS[1]*factor*.5,'Jurkat  (1,694)',5.8,DARK[1],b=True)
    line(2.7,47.65,177.2,47.65)
    text(3,50.45,'293T → Jurkat',5.65,DARK[0],b=True)
    text(3,53.75,'Jurkat → 293T',5.65,DARK[1],b=True)
    line(2.7,56.0,177.2,56.0)
    text(3,57.65,'293T majority in N19',5.5,b=True)
    text(3,60.35,'of 92 cells',5.15,MUTE)
    for i,(x,m) in enumerate(zip(CENTRES,order)):
        v=[vals[m,g] for g in CLS]
        target=[v[0][0]+v[0][1]+v[1][2],v[1][0]+v[1][1]+v[0][2]]
        dest=[top,top+target[0]*factor+gap]; l,r=x-7.25,x+7.25
        for xx,starts,nn in [(l-.45,source,TOTALS),(r,dest,target)]:
            for g in (0,1):box(xx,starts[g],.45,nn[g]*factor,DARK[g])
        for k in [0,1,2]:
            for g in [0,1]:
                d=g if k<2 else 1-g
                so=((0,1,2),(2,1,0))[g]
                ro=([(0,0),(0,1),(1,2)],[(0,2),(1,1),(1,0)])[d]
                start=source[g]+factor*sum(v[g][j] for j in so[:so.index(k)])
                end=dest[d]+factor*sum(v[gg][kk] for gg,kk in ro[:ro.index((g,k))])
                ribbon(l,r,start,end,v[g][k]*factor,(DARK,LIGHT,ERROR)[k][g])
        if m=='harmony' and v[1][1]==4:
            text(x,source[1]-1.53,'4 non-unanimous',6.0,MUTE,ha='center')
            line(x+6.9,source[1]-.64,x+6.3,source[1]-.05,MUTE,.4)
        for g,y in [(0,50.45),(1,53.75)]:
            wrong=v[g][2]
            text(x,y,f'{wrong:,}',5.8,DARK[g] if wrong else MUTE,b=bool(wrong),ha='center')
        text(x,59.1,str(focus[i]),5.85,b=(i==0),ha='center')
    return {'centres_mm':CENTRES,'band_order':order,'n19_concordant':focus,'eligible_N19':92,
            'genotype_cells':TOTALS,'displayed_seed':1,'map_width_mm':17.35,
            'map_limits':[[-22.5,24],[-16.5,30]]}
