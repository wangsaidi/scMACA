"""Publication artwork for the cell-line mixture and structured simulations."""
from importlib.util import module_from_spec, spec_from_file_location
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import re

from lxml import etree
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties,findfont
from matplotlib.transforms import Bbox
import pymupdf as pdf


HERE = Path(__file__).resolve().parent
PT = 72 / 25.4
WIDTH = 183
INK = '#203237'
NS = '{http://www.w3.org/2000/svg}'
SOURCE_TITLE_2 = 'Genotype agreement in a cell-line mixture and distance fidelity within simulated states'


def load_module(path):
    spec = spec_from_file_location('scmaca_pub_' + path.stem, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def first_panel(path):
    """Align the heading style across panels and preserve the rendered maps."""
    source = pdf.open(path)
    tools = load_module(HERE / 'pdf_text.py')
    streams, marks = tools.mark_objects(source)
    headings = [s for s in tools.spans(source[0]) if s['origin'][1]<15]
    assert [s['text'] for s in headings] == ['a','One 293T metatype matches two groups in the mixture']
    objects = [marks[tools.span_key(s)][0] for s in headings]
    assert all(len(marks[tools.span_key(s)])==1 for s in headings)
    assert objects[0][0] == objects[1][0]
    xref = objects[0][0]
    stream = streams[xref]
    for _,start,end in sorted(objects,reverse=True):
        stream = stream[:start] + stream[end:]
    source.update_stream(xref, stream)
    page = source.reload_page(source[0])
    font = findfont(FontProperties(family=['Arial','Liberation Sans','DejaVu Sans'],weight='bold'))
    # The data-drawn scatterplots use the original scale.
    # Only the two heading objects are replaced by the face used in b and c.
    for s,size in zip(headings,(8,7)):
        page.insert_text(s['origin'],s['text'],fontsize=size,fontname='PanelHeading',
                         color=(.125,.196,.215),fontfile=str(font))
    return source


def lower_panel(letter):
    module = load_module(HERE / f'panel_{letter}.py')
    height = 67 if letter == 'b' else 60.2
    retained_height = 60.3 if letter == 'b' else height
    style = {'font.family': ['Arial','DejaVu Sans'], 'font.size': 5.6, 'axes.linewidth': .48,
             'pdf.fonttype': 42, 'svg.fonttype': 'none', 'svg.hashsalt':'scmaca-print-'+letter,
             'axes.unicode_minus': True}
    with plt.rc_context(style):
        figure = plt.figure(figsize=(180/25.4, height/25.4))
        module.draw(figure, [0, 0, 1, 1])
        for axis in figure.axes:
            for label in list(axis.texts):
                value = label.get_text()
                if value == letter:
                    label.set_fontsize(8)
                if value in {'Starting PCs', 'All 92 N19 cells already had a 293T neighbour majority.'} or value.startswith('Across 48,510 neighbour slots'):
                    label.remove()
                if value == 'Fig. S20 query':
                    label.set_text('Traced cell')
        if letter == 'b':
            # Remove the divider of the two sentences now carried in the legend.
            footer_rules = [line for line in figure.axes[0].lines if list(line.get_ydata()) == [62., 62.]]
            assert len(footer_rules) == 1
            footer_rules[0].remove()
        box = Bbox.from_bounds(0, (height-retained_height)/25.4, 180/25.4, retained_height/25.4)
        buffer = BytesIO()
        figure.savefig(buffer, format='pdf', bbox_inches=box, pad_inches=0,
                       metadata={'CreationDate': None, 'ModDate': None})
        editable = BytesIO()
        figure.savefig(editable,format='svg',bbox_inches=box,pad_inches=0,metadata={'Date': None})
        plt.close(figure)
    return pdf.open(stream=buffer.getvalue(), filetype='pdf'), etree.fromstring(editable.getvalue())


def cell_line_svg(out, page_size, sources, positions):
    """Assemble native SVG panels with local drawing IDs and unscaled coordinates."""
    root=etree.Element(NS+'svg',nsmap={None:NS[1:-1],'xlink':'http://www.w3.org/1999/xlink'},
                       width=f'{page_size.width/PT:.7f}mm',height=f'{page_size.height/PT:.7f}mm',
                       viewBox=f'0 0 {page_size.width} {page_size.height}')
    etree.SubElement(root,NS+'title').text='Figure 2. '+SOURCE_TITLE_2
    etree.SubElement(root,NS+'rect',width='100%',height='100%',fill='white')
    headings=list(sources[0].iter(NS+'text'))[:2]
    assert headings[0].text=='a' and 'One 293T metatype' in headings[1].text
    for label,size in zip(headings,(8,7)):
        label.set('style',f"font-weight:700;font-size:{size}px;font-family:Arial,sans-serif;text-anchor:start;fill:{INK}")
    for letter,svg,bounds in zip('abc',sources,positions):
        svg.set('id','panel_'+letter)
        for name,val in [('x',bounds.x0),('y',bounds.y0),('width',bounds.width),('height',bounds.height)]:
            svg.set(name,str(val))
        for child in list(svg):
            if child.tag in [NS+'title',NS+'metadata']:
                svg.remove(child)
        names={el.get('id'):letter+'_'+el.get('id') for el in svg.iterdescendants() if el.get('id')}
        for node in svg.iterdescendants():
            for key,value in list(node.attrib.items()):
                if key=='id':
                    node.set(key,names[value])
                elif key.endswith('href') and value.startswith('#'):
                    node.set(key,'#'+names[value[1:]])
                elif 'url(#' in value:
                    node.set(key,re.sub(r'url\(#([^)]*)\)',lambda m:'url(#'+names[m[1]]+')',value))
        if letter!='a':
            y=bounds.y0-.175*PT
            etree.SubElement(root,NS+'line',x1=str(bounds.x0+2.5*PT),x2=str(bounds.x1-2.5*PT),
                             y1=str(y),y2=str(y),stroke='#cfdbda',attrib={'stroke-width':'.4'})
        root.append(svg)
    assert not list(root.iter(NS+'image'))
    ids=[e.get('id') for e in root.iter() if e.get('id')]
    assert len(ids)==len(set(ids))
    etree.ElementTree(root).write(str(out/'Figure_2_art.svg'),encoding='utf8',xml_declaration=True)


def draw(out, stage):
    from panel_a import build
    build(stage)
    b,svg_b=lower_panel('b')
    c,svg_c=lower_panel('c')
    svg_a=etree.parse(str(stage/'Panel_a.svg')).getroot()
    with first_panel(stage/'Panel_a.pdf') as a, b, c, pdf.open() as target:
        spacing = .35 * PT
        height = sum(doc[0].rect.height for doc in [a,b,c]) + 2 * spacing
        # All three original panels are 180 mm across. Removing the surrounding
        # margins keeps the fixed 293T inset and its lettering at native size.
        page = target.new_page(width=180*PT, height=height)
        y = 0
        positions=[]
        for index, panel in enumerate([a,b,c]):
            native = panel[0].rect
            x = (page.rect.width-native.width)/2
            if index:
                mid = y - spacing/2
                page.draw_line((x+2.5*PT,mid), (page.rect.width-x-2.5*PT,mid),
                               color=(.81,.86,.85), width=.4)
            page.show_pdf_page(native + (x,y,x,y), panel)
            positions.append(native + (x,y,x,y))
            y += native.height + spacing
        assert height < 170 * PT
        spans = [s for block in page.get_text('dict')['blocks']
                 for line in block.get('lines',[]) for s in line['spans']]
        headers = [s for s in spans if s['text'] in ('a','b','c')]
        assert [s['text'] for s in headers] == list('abc')
        assert all(abs(s['size']-8)<.01 for s in headers)
        assert all(s['size'] >= 5 for s in spans)
        assert all((page.rect+(-.3,-.3,.3,.3)).contains(pdf.Rect(s['bbox'])) for s in spans)
        assert not page.get_images(full=True)
        target.set_metadata({'title': 'Figure 2. ' + SOURCE_TITLE_2})
        target.save(out / 'Figure_2_art.pdf', garbage=4, deflate=True, no_new_id=True)
        cell_line_svg(out,page.rect,[svg_a,svg_b,svg_c],positions)
