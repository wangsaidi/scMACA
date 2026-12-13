"""Render the seven English supplementary figures at native size plus a bookmarked reading PDF."""
from pathlib import Path
from tempfile import TemporaryDirectory
from io import BytesIO
from functools import lru_cache
from string import ascii_lowercase
import argparse
import importlib
import os
import re

os.environ.setdefault('SOURCE_DATE_EPOCH','1796688000')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, fontManager
from matplotlib.textpath import TextToPath
from matplotlib.transforms import Bbox
import numpy as np
import pymupdf as pdf
from PIL import Image,ImageOps

HERE=Path(__file__).resolve().parent
COMBINED='Supplementary_figures_1-7_EN.pdf'
INK='#19323b'
AVAILABLE_FONTS = {entry.name for entry in fontManager.ttflist}
FAMILY = next(name for name in ("Arial", "Liberation Sans", "DejaVu Sans") if name in AVAILABLE_FONTS)
STYLE={'font.family':[FAMILY,'DejaVu Sans'],'font.size':7,
       'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#92a3a4','axes.linewidth':.6,
       'axes.labelsize':7,'xtick.labelsize':6.4,'ytick.labelsize':6.4,
       'xtick.color':INK,'ytick.color':INK,'axes.titlesize':7.5,'axes.titlecolor':INK,
       'legend.frameon':False,'legend.fontsize':6.5,'figure.facecolor':'white','axes.facecolor':'white',
       'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'scMACA-supplement-compact'}
PANEL_COUNTS=[4,4,4,5,3,4,3]
PT_PER_MM=72/25.4
PAGE_WIDTH=210*PT_PER_MM
PAGE_HEIGHT=297*PT_PER_MM
# DejaVu Sans has wider glyphs than Arial and its metric-compatible substitute.
LEGEND_SIZE = 8.5 if FAMILY == "DejaVu Sans" else 9
LEADING = 10.8 if FAMILY == "DejaVu Sans" else 11.7
LEGEND_GAP=4*PT_PER_MM
PAGE_MARGIN=18*PT_PER_MM
TEXT_METRICS=TextToPath()
def read_plate(number):
    key=f's{number:02}'
    md=(HERE/'plates'/f'{key}.md').read_text(encoding='utf-8-sig')
    name=md.splitlines()[0].strip('#* ')
    body=re.search(r'^## Caption\s*\n(.*?)(?=^## |\Z)',md,re.M|re.S).group(1).strip()
    body=' '.join(body.replace('**','').split())
    return key,name,body


def vectorise_matrix_layers(fig):
    """Preserve one editable vector tile per original matrix value."""
    for axis in fig.axes:
        for image in list(axis.images):
            values=image.get_array()
            assert values.ndim==2, 'Figure contains an image that is not a scalar matrix'
            left,right,bottom,top=image.get_extent()
            start,end=(top,bottom) if image.origin=='upper' else (bottom,top)
            y=np.linspace(start,end,values.shape[0]+1)
            x=np.linspace(left,right,values.shape[1]+1)
            xlim,ylim=axis.get_xlim(),axis.get_ylim()
            axis.pcolormesh(x,y,values,cmap=image.get_cmap(),norm=image.norm,
                            shading='flat',edgecolors='none',antialiased=False,
                            zorder=image.get_zorder(),rasterized=False)
            image.remove()
            axis.set_xlim(xlim);axis.set_ylim(ylim)
        # Matplotlib otherwise rasterises continuous colour keys by default.
        for collection in axis.collections:
            if collection.get_rasterized():collection.set_rasterized(False)


def legend_parts(number,title,caption):
    """Keep panel references in the prose distinct from panel labels."""
    heading=f'Supplementary Figure {number}. {title.rstrip(".")}.'
    parts=[(heading,'bold')]
    chunks=re.split(r'(?:^|(?<=\.) )([a-e],) ',caption)
    expected=list(ascii_lowercase[:PANEL_COUNTS[number-1]])
    assert chunks[0]=='' and chunks[1::2]==[c+',' for c in expected],number
    for label,body in zip(chunks[1::2],chunks[2::2]):
        parts.extend([(label,'bold'),(body.strip(),'normal')])
    return parts


@lru_cache(maxsize=4096)
def text_width(value,weight):
    prop=FontProperties(family=FAMILY,size=LEGEND_SIZE,weight=weight)
    return TEXT_METRICS.get_text_width_height_descent(value,prop,ismath=False)[0]


def legend_lines(parts,width):
    """Wrap one paragraph. Keep each panel letter with its first word."""
    groups=[]
    for content,weight in parts:
        for word in content.split():
            if groups and groups[-1][0][0] in ('a,','b,','c,','d,','e,') and len(groups[-1])==1:
                groups[-1].append((word,weight))
            else:
                groups.append([(word,weight)])
    def add(row,group):
        result=row.copy()
        for word,weight in group:
            if result and result[-1][1]==weight:
                result[-1]=(result[-1][0]+' '+word,weight)
            else:
                result.append((word,weight))
        return result
    rows=[]; row=[]
    for group in groups:
        trial=add(row,group)
        length=sum(text_width(s,w) for s,w in trial)+text_width(' ','normal')*(len(trial)-1)
        if row and length>width:
            rows.append(row)
            row=add([],group)
        else:
            row=trial
    if row: rows.append(row)
    return rows


def add_legend(fig,parts):
    # Work in the original coordinate system so the 180-mm artwork keeps its scale.
    with BytesIO() as stream:
        fig.savefig(stream,format='pdf')
        with pdf.open(stream=stream.getvalue(),filetype='pdf') as source:
            pix=source[0].get_pixmap(matrix=pdf.Matrix(3,3),colorspace=pdf.csGRAY)
    ink=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width)
    marked=np.flatnonzero(np.any(ink<239,axis=1))
    art_width,art_height=fig.get_size_inches()*72
    top=art_height-marked[0]/3
    bottom=art_height-(marked[-1]+1)/3
    paper_left=(art_width-PAGE_WIDTH)/2
    paper_top=top+13*PT_PER_MM
    first_baseline=bottom-LEGEND_GAP-.74*LEGEND_SIZE
    rows=legend_lines(parts,PAGE_WIDTH-2*PAGE_MARGIN)
    for i,row in enumerate(rows):
        x=paper_left+PAGE_MARGIN
        y=first_baseline-i*LEADING
        for value,weight in row:
            fig.text(x/art_width,y/art_height,value,ha='left',va='baseline',fontsize=LEGEND_SIZE,
                     fontfamily=FAMILY,fontweight=weight,color='#171717')
            x+=text_width(value,weight)+text_width(' ','normal')
    assert y-3-(paper_top-PAGE_HEIGHT)>10*PT_PER_MM,'Legend needs more bottom margin'
    return Bbox.from_bounds(paper_left/72,(paper_top-PAGE_HEIGHT)/72,PAGE_WIDTH/72,PAGE_HEIGHT/72)


def draw_plate(out,number):
    key,title,caption=read_plate(number)
    plate=importlib.import_module('plates.'+key)
    fig=plt.figure(figsize=(180/25.4,208/25.4))
    with plt.rc_context(STYLE):
        plate.build(fig)
        vectorise_matrix_layers(fig)
        viewport=add_legend(fig,legend_parts(number,title,caption))
        stem=out/f'S{number:02}_EN'
        for suffix in ['.pdf','.svg']:
            fig.savefig(stem.with_suffix(suffix),bbox_inches=viewport,pad_inches=0,
                        metadata={'Title':title,'Creator':'scMACA figure sources'})
        # Rasterise the final print page so the PNG also has the identical caption.
        with pdf.open(stem.with_suffix('.pdf')) as printed:
            printed[0].get_pixmap(dpi=180).save(stem.with_suffix('.png'))
    plt.close(fig)
    return title,caption


def readout(out,plates):
    page_images=[]
    with pdf.open() as book:
        for n,(title,caption) in enumerate(plates,1):
            with pdf.open(out/f'S{n:02}_EN.pdf') as source:
                page=source[0]
                assert not page.get_images(full=True),f'S{n} contains raster data layers'
                assert abs(page.rect.width-PAGE_WIDTH)<.01 and abs(page.rect.height-PAGE_HEIGHT)<.01
                spans=[s for b in page.get_text('dict')['blocks'] for line in b.get('lines',[]) for s in line['spans']]
                first=next(s for s in spans if s['text'].startswith('Supplementary Figure '))
                start=first['bbox'][1]
                art=[s for s in spans if s['bbox'][1]<start]
                letters=[s['text'] for s in art if len(s['text'])==1 and s['text'] in ascii_lowercase]
                assert sorted(letters)==list(ascii_lowercase[:PANEL_COUNTS[n-1]]),(n,letters)
                assert min(s['size'] for s in art)>5.99,n
                assert sum(s['text'].startswith('Supplementary Figure ') for s in spans)==1,n
                assert all((page.rect+(-.45,-.45,.45,.45)).contains(pdf.Rect(s['bbox'])) for s in spans),n
                legend=[s for s in spans if s['bbox'][1]>=start]
                assert all(abs(s['size']-LEGEND_SIZE)<.01 for s in legend)
                assert 'Bold' in first['font'] and min(s['bbox'][0] for s in legend)>PAGE_MARGIN-1
                baselines=sorted(set(round(s['origin'][1],2) for s in legend))
                assert np.allclose(np.diff(baselines),LEADING,atol=.02),n
                proof=page.get_pixmap(matrix=pdf.Matrix(3,3),colorspace=pdf.csGRAY)
                ink=np.frombuffer(proof.samples,dtype=np.uint8).reshape(proof.height,proof.width).min(axis=1)<239
                split=int((start-1)*3)
                top_text=split+np.flatnonzero(ink[split:])[0]
                last_plot=np.flatnonzero(ink[:split])[-1]
                assert abs((top_text-last_plot)/3-LEGEND_GAP)<1.2,(n,'Gap below artwork')
                words=[w[4] for w in page.get_text('words') if w[1]>=start-.02]
                expected=' '.join(x for x,_ in legend_parts(n,title,caption))
                assert ' '.join(words)==expected,(n,'Legend text changed at export')
                page_images.append(page.get_pixmap(dpi=144).digest)
                book.insert_pdf(source)
        book.set_toc([[1,f'S{n}. {title}',n] for n,(title,_) in enumerate(plates,1)])
        book.set_metadata({'title':'scMACA | Supplementary figures 1–7','subject':'English supplementary figures and legends'})
        book.save(out/COMBINED,garbage=4,deflate=True,no_new_id=True)
    with pdf.open(out/COMBINED) as doc:
        assert len(doc)==len(doc.get_toc())==7
        assert [p.get_pixmap(dpi=144).digest for p in doc]==page_images


def overview(out):
    ims=[]
    for n in range(1,8):
        with Image.open(out/f'S{n:02}_EN.png') as im:
            im=im.convert('RGB');im.thumbnail((345,400),Image.Resampling.LANCZOS)
            ims.append(ImageOps.expand(im,1,'#ccd7d6'))
    sheet=Image.new('RGB',(4*359+10,2*415+5),'#edf1f1')
    for i,im in enumerate(ims):sheet.paste(im,(8+(i%4)*359+(179 if i>=4 else 0),8+(i//4)*415))
    sheet.save(out/'Preview.png')


def build(out, include_word=False):
    out=out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        staging=Path(tmp)
        with plt.rc_context(STYLE): plates=[draw_plate(staging,n) for n in range(1,8)]
        readout(staging,plates)
        overview(staging)
        if include_word:
            from word_insert import build_word
            build_word(staging)
        for p in staging.iterdir():p.replace(out/p.name)

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--out',type=Path,default=Path('build/supplementary_figures'))
    cli.add_argument('--word', action='store_true', help='Also build the Word document with editable legends.')
    args=cli.parse_args()
    build(args.out, include_word=args.word)
