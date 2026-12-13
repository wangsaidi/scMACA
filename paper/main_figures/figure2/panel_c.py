"""Editable panel c. All three displays are sourced from the frozen simulation tables."""
from pathlib import Path
import hashlib
import json

from matplotlib import colors
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
W,H=180.,63.
METHODS=['scmaca_full_auto','scmaca_centroid_auto','harmony_direct_python_savedPC50',
         'r_fastmnn','scvi','clustermnn_native_nn_graph']
NAMES=['scMACA full','scMACA centroid','Harmony','fastMNN','scVI','ClusterMNN']
COL=['#0B6D70','#318476','#AE592F','#A6607C','#42648F','#795E8B']
INK='#21363D'; SUB='#4E6368'; RULE='#D5DFDD'; AX='#8C9F9C'

def draw(fig,rect,source=None):
    """Draw c, including its title, in a 180 × 63 mm figure-fraction rectangle."""
    left,bot,w,h=rect
    def axes(x,y,width,height):
        return fig.add_axes([left+w*x/W,bot+h*(1-(y+height)/H),w*width/W,h*height/H])
    c=axes(0,0,W,H)
    c.set(xlim=(0,W),ylim=(H,0)); c.axis('off'); c.set_zorder(1)
    def tx(x,y,s,size=5.5,color=INK,bold=False,ha='left'):
        return c.text(x,y,s,fontsize=size,color=color,ha=ha,va='center',
                      weight='bold' if bold else 'normal')
    def line(y): c.plot([3.,177.4],[y,y],lw=.42,c=RULE)
    def style(a,ind,hide_left=False):
        a.patch.set_alpha(0);a.spines[['top','right']].set_visible(False)
        for k in ('left','bottom'):
            a.spines[k].set_color(AX);a.spines[k].set_linewidth(.42)
        a.tick_params(length=1.2,width=.42,colors=SUB,labelsize=5.05,pad=.9)
        if ind:
            a.tick_params(axis='y',labelleft=False)
            if hide_left: a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
    folder=Path(source or HERE/'c_data')
    audit=json.loads((folder/'source_check.json').read_text(encoding='utf8'))
    assert audit['methods']==METHODS
    for name,dig in audit['scores_sha256'].items():
        assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==dig
    cells,ranks,within,shift=(pd.read_csv(folder/n) for n in
        ('rare_c_cells.csv','rare_c_partners.csv','rare_c_seed_pairs.csv','opposing_shift_differences.csv'))
    assert (len(cells),len(ranks),len(within),len(shift))==(120,114,60,180)
    assert cells.batch.unique().tolist()==['batch0'] and cells.group.unique().tolist()==['rare_specific_C']
    assert cells.cell_index.nunique()==20 and ranks.query_index.nunique()==1
    qid=int(ranks.query_index.iat[0]);centres=np.linspace(48.4,167.4,6)
    tx(2.5,2.85,'c',8.5,bold=True)
    tx(8.4,2.85,'Distance fidelity within simulated cell states',7.,bold=True)
    for x,name,co in zip(centres,NAMES,COL):
        tx(x,7.,name,5.9,co,True,'center')
    line(9.00)

    tx(3.,11.15,'Batch-specific rare state C',6.15,bold=True)
    tx(3.,14.05,'Partial overlap · 20 cells',5.4,SUB)
    c.scatter([3.78],[17.5],s=13,edgecolors=INK,linewidth=.7,facecolors='none')
    tx(5.7,17.5,'Fig. S20 query',5.1,SUB)
    tx(19.6,17.4,'Cell ρ',5.15,SUB)
    ramp=colors.LinearSegmentedColormap.from_list('cell_distances',['#436594','#FAF4DD','#CA6137'])
    norm=colors.TwoSlopeNorm(vmin=-.8,vcenter=0,vmax=.8)
    grad=axes(25.4,16.93,9.7,.92);bounds=np.linspace(-.8,.8,97)
    grad.pcolormesh(bounds,[0,1],((bounds[:-1]+bounds[1:])*.5)[None,:],
                    shading='flat',edgecolors='face',linewidth=.04,cmap=ramp,norm=norm)
    grad.axis('off')
    for xx,s in [(25.4,'−0.8'),(30.25,'0'),(35.1,'0.8')]:
        tx(xx,19.62,s,5.05,SUB,ha='center')
    xv=(cells.z1.min()-.11,cells.z1.max()+.11); yv=(cells.z2.min()-.11,cells.z2.max()+.11)
    assert cells.cell_rho.abs().max()<=.8
    for x,m in zip(centres,METHODS):
        d=cells[cells.recipe==m].sort_values('cell_index');query=d[d.cell_index==qid]
        assert len(d)==20 and len(query)==1
        a=axes(x-9.2,9.75,18.4,11.7);a.axis('off');a.set_aspect('equal')
        a.set(xlim=xv,ylim=yv)
        a.scatter(d.z1,d.z2,s=8.,c=d.cell_rho,cmap=ramp,norm=norm,edgecolors='#677673',lw=.19)
        a.scatter(query.z1,query.z2,s=26,facecolors='none',edgecolors=INK,lw=.7)
    line(22.0)

    tx(3.,25.7,'Within-state distance ρ',6.15,bold=True)
    tx(3.,29.2,'x  Independent input (1–10)',5.35,SUB)
    c.plot([4.08,4.08],[31.1,33.86],color='#5A7073',lw=.77,zorder=1)
    c.scatter([4.08],[32.48],s=6.9,c=SUB,edgecolors='white',lw=.20,zorder=2)
    tx(6.3,32.48,'Mean and range (2 seeds)',5.4,SUB)
    tx(3.,42.6,'Mean across inputs',5.7,bold=True)
    means={}
    for i,(x,m) in enumerate(zip(centres,METHODS)):
        d=within[within.recipe==m].sort_values('input_id');arr=d[['seed1','seed18']].to_numpy()
        assert d.input_id.tolist()==sorted(within.input_id.unique()) and arr.shape==(10,2)
        assert arr.min()>-.30 and arr.max()<.65
        ix=np.arange(1,11); v=arr.mean(axis=1); a=axes(x-8.35,24.5,16.7,12.9)
        a.axhline(0,c=AX,lw=.54,zorder=0)
        a.vlines(ix,arr.min(axis=1),arr.max(axis=1),color='#5A7073',lw=.77,zorder=1)
        a.scatter(ix,v,s=6.9,c=COL[i],edgecolors='white',lw=.20,zorder=2)
        a.set(xlim=(.45,10.55),ylim=(-.30,.65),xticks=[1,10],yticks=[-.2,0,.6])
        a.set_yticklabels(['−0.2','0','0.6']);style(a,i,True)
        means[m]=float(v.mean())
        assert np.isclose(means[m],audit['rare_c_mean_two_seed_fidelity'][m],rtol=0,atol=2e-15)
        tx(x,42.6,f'{v.mean():.3f}',5.85,COL[i],True,'center')
    line(45.0)

    tx(3.,47.7,'Opposing batch shifts',6.15,bold=True)
    tx(3.,51.0,'Separate simulation',5.45,SUB)
    tx(3.,54.15,'Δρ relative to Harmony',5.45,SUB)
    tx(3.,57.3,'States A–C · 10 inputs each',5.3,SUB)
    tx(3.,60.4,'Bar   Mean difference',5.2,SUB)
    lim=shift.delta_rho.abs().max()+.018
    for i,(x,m) in enumerate(zip(centres,METHODS)):
        d=shift[shift.recipe==m];a=axes(x-8.35,46.9,16.7,12.1)
        a.axhline(0,color=AX,lw=.55,zorder=0)
        for j,g in enumerate(['type_A','type_B','type_C']):
            dd=d[d.group==g].sort_values('input_id').delta_rho.to_numpy();assert len(dd)==10
            assert np.isclose(dd.mean(),audit['opposing_shift_mean_delta_to_harmony'][m][g])
            a.scatter(j+np.linspace(-.19,.19,10),dd,s=3.6,lw=0,c=COL[i],alpha=.81)
            a.plot([j-.30,j+.30],[dd.mean()]*2,c=COL[i],lw=.88)
        a.set(xlim=(-.45,2.47),ylim=(-lim,lim),xticks=[0,1,2],yticks=[-.1,0,.1])
        a.set_xticklabels(['A','B','C']);a.set_yticklabels(['−0.1','0','0.1']);style(a,i)
    return {'cells':20,'query_index':qid,'partners':19,'partial_overlap_inputs':10,
            'rare_state_batches':['batch0'],'opposing_shift_states':3,'opposing_shift_inputs_per_state':10,
            'rare_state_means':means,'axes_extent_mm':[W,H]}
