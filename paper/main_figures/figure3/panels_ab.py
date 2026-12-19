"""Generate panels a and b from frozen neighbour lists, assays, protein measurements and original input PCA artwork."""
from pathlib import Path
from copy import deepcopy
import argparse, hashlib, io, sys, re
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path as GP
from lxml import etree as ET
import pymupdf as pdf
from PIL import Image
from redraw_locators import draw_inset, include_svg, INSETS

ROOT=Path(__file__).resolve().parent
import neighbours as old
P=72/25.4
W=180.
H={"A":71.0,"B":50.0}
TITLE={"A":"Neighbour lineages and B-cell coverage across assays","B":"CD19 and CD20 in B-cell queries and their neighbours"}
DARK="#213B40"; SUB="#48636A"; RULE="#CDDAD8"; AX="#9AADA9"
GREEN=old.FULL; BROWN=old.BATCH; BL,TAN=old.BLUE,old.OTHER
SVG="http://www.w3.org/2000/svg"

class Sheet:
    def __init__(self,letter):
        self.h=h=H[letter]; self.fig=plt.figure(figsize=(W/25.4,h/25.4),dpi=200)
        self.layer=self.axes(0,0,W,h);self.layer.set(xlim=(0,W),ylim=(h,0));self.layer.axis("off")
        self.text(2.2,3.0,letter.lower(),8.5,bold=True)
        self.text(8.3,3.0,TITLE[letter],7.1,bold=True)
    def axes(self,x,y,w,h):
        return self.fig.add_axes([x/W,1-(y+h)/self.h,w/W,h/self.h])
    def text(self,x,y,s,size=5.25,color=DARK,bold=False,ha="left"):
        return self.layer.text(x,y,s,fontsize=size,color=color,ha=ha,va="center",fontweight="bold" if bold else "normal")
    def line(self,x,y,x2,y2,color=RULE,w=.5,ls='-'):
        self.layer.plot([x,x2],[y,y2],color=color,lw=w,ls=ls,solid_capstyle="butt",dash_capstyle="butt")
    def rect(self,x,y,w,h,c):
        self.layer.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor="none",lw=0))
    def ribbon(self,x0,x1,y0,y1,Y0,Y1,c):
        d=(x1-x0)*.55
        path=GP([(x0,y0),(x0+d,y0),(x1-d,Y0),(x1,Y0),(x1,Y1),(x1-d,Y1),(x0+d,y1),(x0,y1),(x0,y0)],
                [1,4,4,4,2,4,4,4,79])
        self.layer.add_patch(PathPatch(path,facecolor=c,edgecolor="none",alpha=.77))

def scale_axis(ax):
    old.frame(ax)
    ax.tick_params(labelsize=5.05)

def keyline(c,x,y,col,s,ls="-"):
    c.line(x,y,x+4,y,col,1.15,ls); c.text(x+5.35,y,s,5.05,SUB)

def panel_a():
    sheet=c=Sheet('A')
    _,_,_,_,_,_,out=old.data()
    # One key for the two directions. The left-hand input maps are drawn from fixed PC coordinates.
    keyline(c,3.1,52.3,GREEN,'scMACA full')
    keyline(c,26.0,52.3,BROWN,'Batch mean','--')
    c.text(3.1,58.0,'Full − batch (pp)',5.1,SUB)
    for j,v in enumerate(np.linspace(-.45,.45,45)):
        c.rect(26.0+.4*j,57.32,.406,1.34,old.MAP(old.NORM(v)))
    c.text(25.5,58.,'−45',5,SUB,ha='right'); c.text(44.7,58.,'+45',5,SUB)
    c.text(3.1,63.0,'Ribbons',5.1,SUB)
    for dx,lab,col in [(15.,'B',BL),(22.,'T cells',old.T),(34.,'Other',TAN)]:
        c.rect(dx,62.27,1.4,1.4,col); c.text(dx+1.9,63,lab,5.1,SUB)
    c.layer.add_patch(Rectangle((3.1,67.3),2.5,1.8,facecolor='#F7F6EF',edgecolor='#B5C4C1',lw=.28,hatch='///'))
    c.text(6.65,68.22,'No RNA DC reference',5.1,SUB)
    c.line(119.1,6.9,119.1,40.1)
    for q,(ix,first,bg,raw,fra,broad,rank,sets) in enumerate(out):
        l=60.7+59.6*q
        c.text(l,8.05,('RNA → ATAC','ATAC → RNA')[q],6.8,bold=True)
        c.text(l+56.6,8.05,f'{len(ix)} B queries',5.4,SUB,ha='right')
        c.line(l,10.65,l+56.6,10.65)
        c.text(l,14.25,'Query × reference',5.55,bold=True)
        c.text(l+30.7,14.25,'B among 15 neighbours',5.55,bold=True)
        mx,my=l+3.75,17.30; cw,rh=3.02,2.72
        diff=fra[0]-fra[1]
        for j in range(7):
            c.text(mx-.55,my+(j+.5)*rh,old.AB[j],5,SUB,ha='right')
            for k in range(8):
                xx,yy=mx+k*cw+.035,my+j*rh+.035
                if k==7 and q==1:c.layer.add_patch(Rectangle((xx,yy),cw-.08,rh-.08,lw=.24,facecolor='#F7F6EF',edgecolor='#B5C4C1',hatch='///'))
                else: c.rect(xx,yy,cw-.08,rh-.08,old.MAP(old.NORM(diff[j,k])))
        for k in range(8):c.text(mx+(k+.5)*cw,my+7*rh+1.62,old.AB[k],5,SUB,ha='center')
        x0,x1=l+39.20,l+55.7; total_h=18.15;gap=.85;unit=total_h/broad.sum()
        starts=[my,my+total_h/2+gap]
        dest=my+np.r_[0.,np.cumsum(broad.sum(0)[:-1])]*unit+np.array([0.,gap/2,gap]); ypos=dest.copy()
        cats=[BL,old.T,TAN]
        for m,y in enumerate(starts):
            c.rect(x0-.7,y,.7,broad[m].sum()*unit,(GREEN,BROWN)[m])
            c.text(x0-1.15,y+total_h/4,f'{broad[m,0]/broad[m].sum():.1%}',5.7,(GREEN,BROWN)[m],True,'right')
            c.line(x0-5.5,y+total_h/4+1.75,x0-1.2,y+total_h/4+1.75,(GREEN,BROWN)[m],.72,('-','--')[m])
            for j,n in enumerate(broad[m]):
                dh=n*unit;c.ribbon(x0,x1,y,y+dh,ypos[j],ypos[j]+dh,cats[j]);y+=dh;ypos[j]+=dh
        for j,y in enumerate(dest):c.rect(x1,y,.72,broad[:,j].sum()*unit,cats[j])
    c.line(60.7,41.45,177.,41.45)
    c.text(60.7,45.35,'Queries with ≥1 B neighbour',5.9,bold=True)
    c.text(177.,45.35,'Neighbour rank',5.2,SUB,ha='right')
    for q,(ix,first,bg,raw,fra,broad,rank,sets) in enumerate(out):
        l=60.7+59.6*q
        ax=c.axes(l+5.65,49.1,49.1,13.4);scale_axis(ax)
        for m in (0,1):
            ax.step(np.arange(1,16),100*rank[m]/len(ix),where='post',c=(GREEN,BROWN)[m],lw=1.15,ls=('-','--')[m],clip_on=True)
        ax.set(xlim=(1,15.1),ylim=(50,101.5),yticks=(50,100),yticklabels=('50%','100%'),xticks=(1,8,15))
        ax.tick_params(axis='x',pad=1.55); ax.get_xticklabels()[0].set_ha('left'); ax.get_xticklabels()[-1].set_ha('right')
        if q==0:
            # The paired counts align with their rank ticks. The reverse counts are in the caption/source.
            for x,k in ((l+5.65,0),(l+41.1,-1)):
                c.line(x,68.75,x+2.2,68.75,GREEN,.9)
                c.text(x+2.8,68.8,str(rank[0,k]),5.15,GREEN,True)
                c.line(x+7.5,68.75,x+9.9,68.75,BROWN,.9,'--')
                c.text(x+10.5,68.8,str(rank[1,k]),5.15,BROWN,True)
    return sheet

def pcontour(ax,p,bg,lo):
    hh,xe,ye=np.histogram2d(p[bg,0],p[bg,1],bins=20,range=((lo,100),(lo,100)))
    hh=old.smooth_bins(hh);lev=np.unique(np.quantile(hh[hh>0],[.4,.7,.9]))
    ax.contour((xe[:-1]+xe[1:])/2,(ye[:-1]+ye[1:])/2,hh.T,levels=lev,colors=['#C5D2CD'],linewidths=.49)
def protein(c,p,t,bg,sets,x,y,w,h,lo,show_labels=True):
    ax=c.axes(x,y,w,h);scale_axis(ax);pcontour(ax,p,bg,lo);old.scatter_refs(ax,p,sets,t)
    ticks=(lo,100); eps=.65 if lo==0 else .06
    ax.set(xlim=(lo-eps,100+eps),ylim=(lo-eps,100+eps),xticks=ticks,yticks=ticks,
           xlabel='CD19' if show_labels else '',ylabel='CD20' if show_labels else '')
    ax.yaxis.label.set(size=5.05,color=SUB);ax.xaxis.label.set(size=5.05,color=SUB);ax.xaxis.labelpad=.2;ax.yaxis.labelpad=.1
    return ax
def panel_b():
    c=Sheet('B');g,t,xy,r,p,_,out=old.data()
    c.line(86.1,7.05,86.1,41.7);centres=[(3,24.2,61.5),(88.,100.4,131.2)]
    for q,(ids,first,bg,raw,fract,broad,rank,sets) in enumerate(out):
        b0,pcctr,prctr=centres[q]
        c.text(b0,8.2,f'{("RNA","ATAC")[q]} B cell {first} → {("ATAC","RNA")[q]}',6.35,bold=True)
        nb=(t[r[:,first]]==0).sum(1);alls=np.unique(r[:,first,:])
        rx=b0+47.8
        c.text(rx,8.2,'B labels',5.25,SUB)
        c.line(rx+9.0,8.2,rx+11.1,8.2,GREEN,.85); c.text(rx+11.7,8.2,f'{nb[0]}/15',5.5,GREEN,True)
        c.line(rx+19.1,8.2,rx+21.45,8.2,BROWN,.85,'--'); c.text(rx+22.1,8.2,f'{nb[1]}/15',5.5,BROWN,True)
        c.text(pcctr,13.7,'Global PC1 × PC2',5.4,SUB,ha='center')
        pc=c.axes(pcctr-16.,16.45,32.,20.7);pc.axis('off');pc.set(xlim=(-41,27),ylim=(-12,32),aspect='equal')
        hh,xe,ye=np.histogram2d(xy[bg,0],xy[bg,1],bins=(36,25),range=((-41,27),(-12,32)))
        pc.contour((xe[:-1]+xe[1:])/2,(ye[:-1]+ye[1:])/2,hh.T,levels=[1,6,22,56],colors=['#CBD6CF'],linewidths=.45)
        old.scatter_refs(pc,xy,sets,t);pc.scatter(*xy[first],marker='s',s=14,facecolors='none',edgecolors=DARK,lw=.65,zorder=10)
        prw=(31.,20.)[q];px=prctr-prw/2
        ax=protein(c,p,t,bg,sets,px,15.9,prw,19.2,0)
        if q==1:
            assert np.all(p[alls]>=94)
            ax.add_patch(Rectangle((94,94),6,6,ec='#703655',fc='none',lw=.85,zorder=12,clip_on=False))
            zz=162.0;c.text(zz,13.1,'RNA references, 94–100',5.4,'#703655',True,'center')
            protein(c,p,t,bg,sets,zz-10.9,15.9,21.8,19.2,94,show_labels=False)
    c.line(3,43.,177.5,43.)
    for x,s,lab in [(4.2,'o','Full only'),(24.2,'^','Batch only'),(49.,'D','Both'),(76.8,'s','Query')]:
        c.layer.plot([x],[46.5],marker=s,ls='none',ms=3.25,mfc='none' if s=='s' else SUB,mec=SUB,mew=.5);c.text(x+2.,46.5,lab,5.1,SUB)
    for x,col,lab in [(108.,BL,'B reference'),(143.,TAN,'Other reference')]:
        c.rect(x,45.78,1.4,1.4,col);c.text(x+2.4,46.5,lab,5.1,SUB)
    return c

def save(out,letter,c):
    fp,fs=io.BytesIO(),io.BytesIO()
    c.fig.savefig(fp,format='pdf',metadata={'Title':'Figure 3'+letter.lower()+'. '+TITLE[letter],'CreationDate':None,'ModDate':None})
    c.fig.savefig(fs,format='svg',metadata={'Title':TITLE[letter],'Date':None});plt.close(c.fig)
    svg=ET.fromstring(fs.getvalue())
    with pdf.open(stream=fp.getvalue(),filetype='pdf') as doc:
        page=doc[0]
        if letter=='A':
            inset = draw_inset(1, out)
            destination = INSETS[1][-1]
            with pdf.open(inset.with_suffix(".pdf")) as locator:
                page.show_pdf_page(destination, locator, 0)
            include_svg(svg, inset.with_suffix(".svg"), destination)
        doc.save(out/f'Panel_{letter}.pdf',deflate=True,garbage=4,no_new_id=True)
        pix=page.get_pixmap(matrix=pdf.Matrix(300/72,300/72),alpha=False)
        Image.frombytes('RGB',(pix.width,pix.height),pix.samples).save(out/f'Panel_{letter}.png',dpi=(300,300))
    ET.ElementTree(svg).write(str(out/f'Panel_{letter}.svg'),encoding='utf8',xml_declaration=True)

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':5.3,'axes.linewidth':.5,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'cross-assay-neighbours','figure.facecolor':'white'}):
        save(out,'A',panel_a());save(out,'B',panel_b())
