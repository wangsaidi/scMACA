"""A first-result panel with the author's original three plots as a uniform vector inset."""
import argparse
import csv
from redraw_locators import draw_inset, include_svg
from io import BytesIO
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from lxml import etree as E
import numpy as np
from PIL import Image
import pymupdf as pdf

HERE=Path(__file__).resolve().parent
W,H=180.,48.
PT=72/25.4
INK="#20363B";SUB="#4E6267";RULE="#D1DCDA";TEAL="#097375"
COLOURS=(TEAL,"#79588F","#BB853D","#BBC4C5")
STYLE={'font.family':'DejaVu Sans','font.size':6.1,'axes.linewidth':.45,'svg.fonttype':'none',
       'svg.hashsalt':'scmaca-final-first-result-panel-a','pdf.fonttype':42,'figure.facecolor':'white'}
def box(x,y,w,h):return [x/W,1-(y+h)/H,w/W,h/H]
def build(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    data=HERE/'data'
    inset = draw_inset(0, out)
    x,y = 2.7,6.35
    x0,y0,x1,y1 = 1.5,13.85,88.85,60.82
    sc = .875
    with np.load(data/'ab_source.npz') as d:
        xy=d['a_xy'];nodes=d['a_node'];labs=d['a_label_293t'];targets=d['target'].tolist()
    assert xy.shape==(3388,2)
    with (data/'a_genotype_counts.csv').open(encoding='utf-8-sig',newline='') as handle:
        rows=[{k:int(v) for k,v in r.items()} for r in csv.DictReader(handle)]
    assert [r['node'] for r in rows]==targets==[13,19]
    with plt.rc_context(STYLE):
        fig=plt.figure(figsize=(W/25.4,H/25.4),dpi=180)
        a=fig.add_axes([0,0,1,1]);a.set(xlim=(0,W),ylim=(H,0));a.axis('off')
        def t(x,y,s,fs=6.05,col=INK,align='left',bold=False):
            a.text(x,y,s,fontsize=fs,color=col,weight='bold' if bold else 'normal',ha=align,va='center')
        t(2.5,2.85,'a',8.5,bold=True)
        t(8.4,2.85,'One 293T metatype matches two groups in the mixture',7,bold=True)
        a.plot([82.3,82.3],[6.5,46.2],lw=.45,c=RULE)
        t(85.4,8.2,'Reference metatype N0 and its two matched groups',6.65,bold=True)
        a.scatter([157.8],[8.2],s=10,c=TEAL,linewidth=0)
        t(159.7,8.2,'Matched cells',5.65,SUB)
        for i,r in enumerate(rows):
            c=108.3+i*46.7
            m=nodes==r['node'];n=r['total'];lab=r['benchmark_293T']
            assert m.sum()==n and labs[m].sum()==lab
            snv=[r[k] for k in ('snv_293T','snv_Jurkat','snv_mixed','snv_no_call')]
            assert sum(snv)==n
            t(c,13.3,f"N{r['node']}",6.35,align='center',bold=True)
            pc=fig.add_axes(box(c-10.5,14.3,21.,19.25))
            pc.set(xlim=(-22.5,24),ylim=(-16.5,30),aspect='equal');pc.axis('off')
            pc.scatter(xy[~m,0],xy[~m,1],s=.64,c='#C7CED1',alpha=.65,edgecolors='none')
            pc.scatter(xy[m,0],xy[m,1],s=.99,c=TEAL,alpha=.73,edgecolors='none')
            t(c,33.8,f'{lab:,}/{n:,} labelled 293T',5.7,SUB,'center')
            t(c,37.7,f'{snv[0]:,}/{n:,} SNV-assigned 293T',6.15,TEAL,'center',True)
            l=c-16.2
            for v,co in zip(snv,COLOURS):
                ww=32.4*v/n
                if ww:a.add_patch(Rectangle((l,40.1),ww,.88,facecolor=co,edgecolor='none'))
                l+=ww
            if snv[0]!=n:
                t(c,44.1,f'{snv[1]} Jurkat · {snv[2]} mixed · {snv[3]} no call',5.55,SUB,'center')
        b,v=BytesIO(),BytesIO()
        fig.savefig(b,format='pdf',metadata={'CreationDate':None,'ModDate':None})
        fig.savefig(v,format='svg',metadata={'Date':None})
        plt.close(fig)
    with pdf.open(stream=b.getvalue(),filetype='pdf') as dst,pdf.open(inset.with_suffix(".pdf")) as left:
        pg=dst[0]
        dest=pdf.Rect(x*PT,y*PT,(x+(x1-x0)*sc)*PT,(y+(y1-y0)*sc)*PT)
        pg.show_pdf_page(dest,left,0,keep_proportion=True)
        dst.set_metadata({'title':'One 293T metatype matches two groups in the mixture'})
        dst.save(out/'Panel_a.pdf',garbage=4,deflate=True,no_new_id=True)
        p=pg.get_pixmap(matrix=pdf.Matrix(300/72,300/72),alpha=False)
        Image.frombytes('RGB',(p.width,p.height),p.samples).save(out/'Panel_a.png',dpi=(300,300))
    svg=E.fromstring(v.getvalue())
    include_svg(svg, inset.with_suffix(".svg"), dest)
    E.ElementTree(svg).write(str(out/'Panel_a.svg'),encoding='utf-8',xml_declaration=True)
    return {'width_mm':W,'height_mm':H,'preserved_left_scale':sc,'input_cells':len(xy)}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=HERE);print(build(p.parse_args().output))
