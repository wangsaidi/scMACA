"""Lay out the approved blood and marrow graphics at final print size."""
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import re

from lxml import etree as ET
from matplotlib.font_manager import FontProperties, findfont
import numpy as np
import pymupdf as pdf



MM = 72 / 25.4
WIDTH = 183
INK = (.075, .15, .16)
MUTED = (.23, .32, .33)
RULE = (.77, .82, .81)



@dataclass(frozen=True)
class Tile:
    """The source crop, target horizontal slot and top edge are in millimetres."""
    crop: tuple
    slot: tuple
    top: float
    scale: float
    fill_width: bool = False

    def transform(self):
        x0,y0,x1,y1 = self.crop
        left,right = self.slot
        sx = (right-left)/(x1-x0) if self.fill_width else self.scale
        width = (x1-x0)*sx
        x = (left+right-width)/2
        target = pdf.Rect(x,self.top,x+width,self.top+(y1-y0)*self.scale)*MM
        return sx, target


def layouts(n):
    if n == 3:
        return [
            Tile((0,5.6,59.2,70.4),(0,58),5.4,.75),
            Tile((59.2,5.6,118,70.4),(58,119.5),5.4,.75,True),
            Tile((118,5.6,180,70.4),(119.5,182),5.4,.75,True),
            Tile((0,78.6,84.6,122.2),(0,85),60.0,.74),
            Tile((84.6,78.6,180,122.2),(85,183),60.0,.74),
            Tile((0,123.2,90,179.3),(0,91.5),93.5,.70),
            Tile((90,123.2,180,179.3),(91.5,183),93.5,.70),
            Tile((0,188,44,222.2),(0,40),139.3,.77),
            Tile((44,189.7,180,219.9),(39,183),139.6,.87),
        ]
    return [
        Tile((0,9.3,73.9,56.7),(0,75),5.1,.72),
        Tile((73.9,9.3,180,56.7),(75,183),5.1,.72),
        Tile((0,59.4,84.8,111.7),(0,86),40.3,.68),
        Tile((84.8,59.4,180,111.7),(86,182),40.3,.68,True),
        Tile((0,122.8,89.7,178.6),(0,91.5),82.1,.62),
        Tile((89.7,122.8,180,178.6),(91.5,183),82.1,.62),
        Tile((0,181.4,88.7,232.0),(0,90.5),117.6,.65),
        Tile((90.6,181.4,180,232.0),(93,181.5),117.6,.65,True),
        Tile((0,233.8,180,256.1),(1,182),152,.77,True),
    ]


def vectorise_marrow_tiles(doc):
    """Replace two 16×16 data grids and their colour keys with the same RGB cells."""
    images = doc[0].get_images(full=True)
    assert len(images) == 4
    stream_ids = {xref for xref,_,_,_ in doc[0].get_xobjects()}
    for xref,mask,w,h,_,_,_,name,*_ in images:
        token=f'/{name} Do'.encode()
        streams=[i for i in stream_ids if token in (doc.xref_stream(i) or b'')]
        assert len(streams)==1
        rgb=np.frombuffer(pdf.Pixmap(doc,xref).samples,np.uint8).reshape(h,w,3)
        visible=np.ones((h,w),dtype=bool)
        if mask:
            alpha=np.frombuffer(pdf.Pixmap(doc,mask).samples,np.uint8).reshape(h,w)
            assert set(np.unique(alpha)) <= {0,255} and (h,w)==(16,16)
            visible=alpha>0
        # Colour keys repeat the same strip on every row.
        row_step=h if np.all(rgb==rgb[0]) and np.all(visible==visible[0]) else 1
        commands=['q',f'{1/w:.12g} 0 0 {1/h:.12g} 0 0 cm']
        for y in range(0,h,row_step):
            start=0
            while start < w:
                end=start+1
                while end < w and visible[y,end]==visible[y,start] and np.array_equal(rgb[y,end],rgb[y,start]):
                    end+=1
                if visible[y,start]:
                    colour=' '.join(f'{k/255:.7f}' for k in rgb[y,start])
                    commands.append(f'{colour} rg {start} {h-y-row_step} {end-start} {row_step} re f')
                start=end
        commands.append('Q')
        target=streams[0]
        doc.update_stream(target,doc.xref_stream(target).replace(token,'\n'.join(commands).encode()))
        for i in range(1,doc.xref_length()):
            if doc.xref_get_key(i,name)==('xref',f'{xref} 0 R'):
                doc.xref_set_key(i,name,'null')
    assert not doc[0].get_image_info()


# Text is positioned on the 183 mm design grid. These sizes and offsets are
# in points on the printed 180 mm plate, with positive y pointing downwards.
# Select by tile and label so adding a mark cannot renumber unrelated labels.
_DIRECTIONS = {"RNA → ATAC", "ATAC → RNA"}
_ASSAYS = {"RNA", "ATAC"}


def _blood_type(tile, label, y):
    """Return minimum point size and x/y offsets for a Figure 3 label."""
    if tile == 0:  # PC map, cell keys and ribbon legend
        if label in {"B", "Other"}:
            if y < 110:
                return 5.9, (1 if label == "B" else .8), 0
            return 5.9, (.9 if label == "B" else 1), 0
        return {
            "scMACA full": (5.9, 0, 0), "Batch mean": (5.75, 3.5, 0),
            "Full − batch (pp)": (5.75, -7.5, 0),
            "−45": (5.6, -1, 0), "+45": (5.6, 1.1, 0),
            "Ribbons": (5.9, -1, 0), "T cells": (5.9, .5, 0),
            "No RNA DC reference": (5.9, 0, 0),
            "NK": (5.9, 1, 0), "Monocytes": (5.9, 4.2, 0),
            "PC1": (6, 2, 0), "PC2": (6, 0, -1),
            "Same global PCA axes": (5.9, 2, 1.3),
        }.get(label)
    if label in _DIRECTIONS:
        return 5.65, 0, 0
    if tile in (1, 2):  # Lineage matrices and coverage curves
        if label in {"B", "NK", "E8", "N8", "N4", "E4", "Mo", "DC", "Mo DC"}:
            if y < 81:  # row labels
                return 5.55, -1.05, .22
            return 5.4, (.58 if label == "Mo DC" else 0), 1.1
        if label in {"1", "8", "15"}:
            return 5.65, 0, 1
        if label in {"50%", "100%"}:
            return 5.6, -1.25, .2
        if label == "Neighbour rank":
            return 6, -3, 0
    if tile in (3, 4):  # Paired PC and surface-protein views
        if label.startswith(("RNA B cell ", "ATAC B cell ")):
            return 5.65, (4 if tile == 4 else 0), 0
        if label in {"Full only", "Batch only", "Both", "Query", "B reference", "Other reference"}:
            return 5.95, 0, .5
        if label in {"0", "94", "100"}:
            return (5.65, 0, 1.15) if y > 231 else (5.65, -1.35, -.4)
        return {
            "B labels": (5.75, -2.4, 0), "Global PC1 × PC2": (5.95, 0, 0),
            "CD19": (6, 0, 1.3),
            "CD20": (6, -1.2, 0) if tile == 3 else (5.95, 4.4, 0),
        }.get(label)
    if tile in (5, 6):  # CD19/CD20 error panels
        if label in {"0", "60", "120"}:
            return (5.6, 0, 1.25) if y > 342 else (5.6, -1.6, -.4)
        if label in {"scMACA", "Batch mean"}:
            return 5.55, 0, 0
        if label.startswith(("Full = centroid", "Dots, seed")):
            return 5.5, 0, 0
        return {
            "scMACA error": (6, 0, 1.7), "Batch-mean error": (6, -3.3, 0),
            # Place the label above its inset, clear of the diagonal.
            "0–15 zoom": (5.95, 1.75, -22.2),
            "B references only": (5.65, 0, -.95), "All reference cells": (5.65, 0, -.95),
        }.get(label)
    if tile == 7:
        return {"PC1": (5.85, .5, 4.4), "PC2": (5.85, 0, -1.2)}.get(label)
    if tile == 8:  # Dendritic-cell distances
        if label in {"0.4", "1", "1.7"}:
            return (6, 0, 1.4) if y > 448 else (6, -2.6, -.4)
        if label in {"scMACA¹", "Global PCA", "Batch mean", "Harmony", "Scanorama", "fastMNN", "ClusterMNN"}:
            return 5.55, 0, 0
    return None


def _marrow_type(tile, label, x, y):
    """Return minimum point size and x/y offsets for a Figure 4 label."""
    if tile in (0, 1) and label == "PC2":
        return 6, -2, 0
    if label in _DIRECTIONS:
        return (5.65 if tile in (1, 7) else 5.7), 0, 0
    if tile == 0:  # B-neighbour counts on PC axes
        if label.lstrip("−").isdigit():
            if y > 100:  # colour key
                return 5.65, 0, 2.5
            return (5.65, 0, 1.05) if y > 86 else (5.65, -1.45, 0)
        return {
            "Input PC1": (6, 2, .65), "scMACA − batch mean": (5.95, 0, 0),
        }.get(label)
    if tile == 1:  # Four adjacent views of the same nucleus
        if label in {"−10", "0", "10"}:
            if y < 86:
                return 5.6, -1.5, 0
            # The opposing ticks at the two shared plot boundaries need room.
            inset = 300 < x < 325 or 401 < x < 426
            return 5.5, ({"10": -.75, "−10": .7}.get(label, 0) if inset else 0), .85
        if label in {"scMACA", "Seurat CCA"}:
            return 5.7, 0, 0
        if label in {"Query nucleus", "B reference", "Other reference"}:
            return 5.7, 0, 1.15
        if label == "Input PC1":
            return 5.9, 0, 2.35
    if tile == 2:  # Comparison grids and marginal bars
        if label.isdigit():
            if y > 201:
                return 5.6, 0, 1.4
            return (5.65, 0, .95) if y > 189 else (5.65, -1.5, -.4)
        return {
            "scMACA": (6, -1.3, 0), "Batch mean": (6, 0, 1.55),
            "B queries (%)": (5.9, 0, 0), "Marginal bars 0–40%": (5.65, 4, 0),
        }.get(label)
    if tile == 3:
        if label in {"scMACA", "Batch mean", "Seurat CCA"}:
            return 5.7, 0, 0
        if label in _ASSAYS:
            return 5.8, 0, 1.2
        if label == "B neighbours (of 15)":
            return 5.9, 0, .8
        if label in {"0", "1–7", "8–14", "15"}:
            return 5.9, 2, .65
    if tile in (4, 5):  # Paired-profile diagrams
        if label in _ASSAYS:
            return 5.85, -3.85, 0
        if label in {"Top 15 neighbours", "Measured partner"}:
            return 5.5, 0, .4
        if label.startswith("Naive CD20+ B cell"):
            return 5.45, 0, 0
    if tile in (6, 7):  # Bidirectional ranks and recall
        if label in {"scMACA", "Seurat CCA"}:
            return (5.65, 0, 0) if tile == 6 else (5.95, 3.75, .3)
        if label == "ATAC → RNA rank":
            return 5.85, -5, 0
        if label in {"RNA → ATAC rank", "Neighbours searched"}:
            return 6, 0, 1.6
        if label.isdigit():
            if y < 340:
                return 5.65, (-.85 if label == "1" else 1), -.5
            return (5.65, 0, 1.45) if y > 392 else (5.65, -1.65, -.25)
        if label.startswith("Top 15 in both directions"):
            return 5.65, 0, 1
        return {"Nuclei / bin (log)": (5.65, 0, .8), "Recall (%)": (6, -1.95, 0)}.get(label)
    if tile == 8:  # Within-donor strip
        if label.startswith(("Left ", "Right ")):
            return 6, 0, 0
        if label in {"Each side", "0–100%", "0–50%"}:
            return 5.6, -2, .4
        if label in {"B neighbours", "Partner in top 15"}:
            return 5.7, .8, .3
        if 444 < y < 455 and x > 110:
            # Two-line column headers straddle the single-line baseline.
            return 5.45, 0, (-.55 if y < 449 else .6 if y > 451 else 0)
    return None


def print_type(number, tile, value, x, y, size):
    """Return the label's design coordinates and its final size in points."""
    grid = WIDTH / 180
    label = " ".join(value.split())
    style = (_blood_type(tile, label, y / grid) if number == 3
             else _marrow_type(tile, label, x / grid, y / grid))
    if style is None:
        # Previously unstyled local headings, counts, percentage labels and
        # reference scores must remain legible at the 180 mm print width.
        minimum = 5.65
        if number == 3 and tile in (5, 6) and "/" in label:
            minimum = 5.55
        if number == 4 and tile == 8:
            minimum = 5.55
        return x, y, max(float(size), minimum)
    minimum, dx, dy = style
    return x + dx * grid, y + dy * grid, max(float(size), minimum)


class Lettering:
    def __init__(self,page):
        self.page=page
        self.fonts={}
        for bold,weight in [(False,'normal'),(True,'bold')]:
            file=findfont(FontProperties(family=['Arial', 'Liberation Sans', 'DejaVu Sans'],weight=weight))
            name='ArtBold' if bold else 'ArtRegular'
            page.insert_font(fontname=name,fontfile=str(file))
            self.fonts[bold]=(name,pdf.Font(fontfile=str(file)))

    def draw(self,x,y,value,size,bold=False,colour=INK,align='left',rotate=0):
        # Convert final-point type sizes to the 183 mm layout grid.
        size *= WIDTH / 180
        name,font=self.fonts[bold]
        advance=font.text_length(value,fontsize=size)
        offset={'left':0,'centre':.5,'right':1}[align]*advance
        if rotate: y+=offset
        else: x-=offset
        self.page.insert_text((x,y),value,fontname=name,fontsize=size,
                              rotate=rotate,color=colour)

    def heading(self,y,letter,title,note=''):
        self.draw(1.4*MM,y*MM,letter,8,True)
        self.draw(5.7*MM,y*MM,title,7,True)
        if note:
            self.draw(181.7*MM,y*MM,note,5.8,colour=MUTED,align='right')
        if letter!='a':
            self.page.draw_line((1.2*MM,(y-3.65)*MM),(181.8*MM,(y-3.65)*MM),color=RULE,width=.35)

    def tile_text(self,tile,lines,number,tile_index):
        x0,y0,x1,y1=tile.crop
        sx,target=tile.transform()
        for span,direction in lines:
            bbox=pdf.Rect(span['bbox'])
            center=(bbox.tl+bbox.br)/2
            if not(x0 <= center.x/MM < x1 and y0 <= center.y/MM < y1):
                continue
            value=span['text'].strip()
            if not value: continue
            rotate=90 if direction[1]<-.9 else 0
            colour=pdf.sRGB_to_pdf(span['color'])
            bold='bold' in span['font'].lower()
            size=np.clip(span['size']*tile.scale,5.,7.)
            ox,oy=span['origin']
            legend_keys={'Full only','Batch only','Both','Query','B reference','Other reference',
                         'scMACA full','T cells','Other','No RNA DC reference',
                         'Measured partner','Top 15 neighbours','Full − batch (pp)'}
            align='left' if value in legend_keys or value.startswith('◆') else 'centre'
            x=target.x0+((ox if rotate or align=='left' else center.x)-x0*MM)*sx
            y=target.y0+((center.y if rotate else oy)-y0*MM)*tile.scale
            if value.startswith('◆'):
                radius=1.35
                diamond=[(x-radius,y-1.3),(x,y-1.3-radius),(x+radius,y-1.3),(x,y-1.3+radius)]
                self.page.draw_polyline(diamond,closePath=True,color=None,fill=INK)
                value='Query nucleus'
                x+=3.2
                align='left'
            if value=='0–15 zoom':
                x+=1.5
            if value.replace('\xa0',' ')=='scMACA error':
                y+=2*WIDTH/180
            if value.replace('\xa0',' ')=='Input PC1' and tile.crop==(0,9.3,73.9,56.7):
                # Put the shared x-axis label after the two maps, clear of
                # their tick labels and the continuous colour key below.
                x=target.x1+4.4*MM
            x, y, size = print_type(number, tile_index, value, x, y, size)
            self.draw(x,y,value,size,bold,colour,align,rotate)


def write_svg(path,art,overlay,tiles):
    ns='http://www.w3.org/2000/svg'
    link='http://www.w3.org/1999/xlink'
    tag=lambda name: f'{{{ns}}}{name}'
    width,height=overlay.rect.width,overlay.rect.height
    root=ET.Element(tag('svg'),nsmap={None:ns,'xlink':link},width='183mm',height='170mm',
                    viewBox=f'0 0 {width:.8f} {height:.8f}')
    defs=ET.SubElement(root,tag('defs'))
    # Store the approved data artwork once. Every crop references the same geometry.
    original=ET.fromstring(art.get_svg_image(text_as_path=False).encode())
    # The PDF renderer emits the same cell glyph at thousands of positions.
    # Keep one editable copy of each repeated outline, with separate placements.
    paths=original.findall('.//'+tag('path'))
    counts=Counter(p.get('d') for p in paths)
    repeated={}
    for d,count in counts.items():
        if count>2 and len(d)>50:
            name=f'marker-outline-{len(repeated)}'
            ET.SubElement(defs,tag('path'),id=name,d=d)
            repeated[d]=name
    for p in paths:
        id_=repeated.get(p.get('d'))
        if id_:
            p.tag=tag('use')
            del p.attrib['d']
            p.set(f'{{{link}}}href','#'+id_)
    group=ET.SubElement(defs,tag('g'),id='approved-artwork')
    for node in list(original): group.append(node)
    for i,tile in enumerate(tiles):
        sx,dest=tile.transform()
        x0,y0,x1,y1=tile.crop
        x=dest.x0-sx*x0*MM
        y=dest.y0-tile.scale*y0*MM
        clip_id=f'plate-window-{i}'
        clip=ET.SubElement(defs,tag('clipPath'),id=clip_id)
        ET.SubElement(clip,tag('rect'),x=f'{dest.x0:.6f}',y=f'{dest.y0:.6f}',
                      width=f'{dest.width:.6f}',height=f'{dest.height:.6f}')
        view=ET.SubElement(root,tag('g'),{'clip-path':f'url(#{clip_id})'})
        ET.SubElement(view,tag('use'),{f'{{{link}}}href':'#approved-artwork',
                      'transform':f'matrix({sx:.9f} 0 0 {tile.scale:.9f} {x:.7f} {y:.7f})'})
    top=ET.fromstring(overlay.get_svg_image(text_as_path=False).encode())
    for node in top.iter():
        for key,value in list(node.attrib.items()):
            if key=='id': node.set(key,'label-'+value)
            elif key.endswith('href') and value.startswith('#'): node.set(key,'#label-'+value[1:])
            elif 'url(#' in value: node.set(key,value.replace('url(#','url(#label-'))
    for node in list(top): root.append(node)
    ET.ElementTree(root).write(str(path),encoding='UTF-8',xml_declaration=True)


def build(number, path, out):
    with pdf.open(path) as source,pdf.open() as book,pdf.open() as overlay:
        original=source[0]
        lines=[(span,line['dir']) for block in original.get_text('dict',flags=pdf.TEXTFLAGS_TEXT)['blocks']
               for line in block['lines'] for span in line['spans']]
        if number==4: vectorise_marrow_tiles(source)
        # Extract the original scatter, line, contour and ribbon layers intact.
        content=set(original.get_contents())|{ref for ref,_,_,_ in original.get_xobjects()}
        for ref in content:
            stream=source.xref_stream(ref)
            if stream and b'BT' in stream:
                stream=re.sub(rb'(?<!\S)BT\b.*?\bET(?!\S)',b'',stream,flags=re.S)
                source.update_stream(ref,stream)
        original=source.reload_page(original)
        assert not original.get_text().strip()
        # All original labels are redrawn in the separate Arial overlay.
        # Remove stale font references from the now graphics-only dictionaries
        # so production preflight sees only fonts that actually print.
        for ref in {original.xref}|{item[0] for item in original.get_xobjects()}:
            resource_type,value=source.xref_get_key(ref,'Resources')
            if source.xref_get_key(ref,'Resources/Font')[0]=='null':
                continue
            if resource_type=='xref':
                source.xref_set_key(int(value.split()[0]),'Font','null')
            elif resource_type=='dict':
                source.xref_set_key(ref,'Resources/Font','null')
        assert not original.get_fonts(full=True)
        page=book.new_page(width=WIDTH*MM,height=170*MM)
        top=overlay.new_page(width=page.rect.width,height=page.rect.height)
        lab=Lettering(top)
        tiles=layouts(number)
        for tile in tiles:
            clip=pdf.Rect(tile.crop)*MM
            page.show_pdf_page(tile.transform()[1],source,0,clip=clip,keep_proportion=False)
        for tile_index, tile in enumerate(tiles):
            lab.tile_text(tile, lines, number, tile_index)
        if number==3:
            lab.heading(3.4,'a','Neighbour lineages and B-cell coverage across assays','Both scMACA fits returned input PCs')
            lab.heading(58.6,'b','CD19 and CD20 in B-cell queries and their neighbours')
            lab.heading(138.3,'c','Separation of dendritic cells annotated only in ATAC','Normalised mean distances · seed 1')
            lab.draw(2*MM,168.7*MM,'¹ Full and centroid equal the shared input PCs.',5.75,colour=MUTED)
            lab.draw(181.7*MM,168.7*MM,'x, mean distance to other DCs    y, lowest mean distance to another type    ·    Below the diagonal, another type is closer',5.8,
                     colour=MUTED,align='right')
        else:
            lab.heading(3.4,'a','B-lineage retrieval by query assay','693 B nuclei · 10 donors')
            lab.heading(80.4,'b','Retrieval of the paired profile from the same nucleus','5,049 paired nuclei')
        page.show_pdf_page(page.rect,overlay,0)
        book.set_metadata({'title':f'Figure {number}. '+('Unpaired blood profiles' if number==3 else 'Paired marrow profiles')})
        book.subset_fonts()
        book.save(Path(out)/f'Figure_{number}_art.pdf',garbage=4,deflate=True,no_new_id=True)
        write_svg(Path(out,f'Figure_{number}_art.svg'),original,top,tiles)
