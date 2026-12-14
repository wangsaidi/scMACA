"""Reposition original PDF elements. No plots are rerendered.
Usage: python layout_supplement.py original.pdf scMACA_Supplementary_Figures.pdf --qa qa
Requires Python 3.10+ and PyMuPDF 1.27.2.2. No other files needed.
Only the frozen PDF identified by SHA256 is supported. Coordinates refer to 1.4x QA previews.
Panels use rigid translations. The captions are justified with the embedded fonts.
All text remains selectable. No rasterization, replication of hidden text or overpainting.
"""
import argparse, collections, hashlib, json, re
from pathlib import Path
import pymupdf as fitz

DIGEST='87748b18f4a3028ab7f2fc54e3f1128537e0b86c4e713f40b03595bd22f38421'
S=1.4
CAPS=[730,790,782,789,776,786,775]
CAP_OFFSET=[62,16,45,44,46,44,40]

def move(n,x,y,w,h,t):
    """Translations in preview pixels, y down."""
    if w>805 and h>1100: return 0,0  # page background
    if y>CAPS[n-1]: return 0,CAP_OFFSET[n-1]  # entire caption
    if n==1:
        if y<317:
            if y<77: return (-22 if x<430 else 13),0
            if x<432:
                if y>290: return -12,2
                return (-19 if x<264 else -5),(-7 if y<252 else -3)
            return 13,(-7 if y<260 else 0)
        if y<330: return 0,9
        if y<350: return -22,18
        if y<374: return 15,18
        if y<541: return (-17 if x<263 else -3 if x<514 else 17),21
        if y<555: return 0,30
        if y<582: return -22,39
        return (-10 if x<590 else 14),45
    if n==2:
        col=-19 if x<397 else 0 if x<575 else 17
        if y<68: return -22,-8
        if y<225:
            if y<90: return (-19 if x<480 else 17),-6
            # Room for the mean column next to the third matrix's long heading.
            if x>713: col+=6
            return col,-6
        if y<243: return 0,-4
        if y<274: return -22,-3
        if y<399: return col,-3
        if y<416: return 0,-3
        if y<431: return 0,-1
        if y<457: return -22,1
        if y<480: return 15,-2
        if y<585: return col,0
        if y<623: return 0,-1
        if y<634: return 0,2
        if y<658: return -22,4
        if y<675: return 15,1
        if y<770: return (-10 if x<326 else 0 if x<547 else 13),2
        return 0,1
    if n==3:
        if y<70: return -8,0
        if y<290:
            if x<345:
                if y<94 or y>243: return -10,3
                if y<121: return -4,3
                return (-17 if x<236 else -4),3
            if y<111: return 10,3
            return (4 if x<604 else 17),3
        if y<302: return 0,9
        if y<571:
            if x<417: return -8,16
            if y<350: return 6,16
            return (2 if x<555 else 8 if x<662 else 16),(13 if y<452 else 20)
        if y<588: return 0,24
        if y<611: return -8,29
        if x<330 and y>742: return -4,30
        return (-7 if x<218 else -1 if x<330 else 9 if x<523 else 18),30
    if n==4:
        if y<370:
            if x<375: return -8,0
            if y<74: return 7,0
            if y<298: return (-7 if x<523 else 0 if x<592 else 7 if x<661 else 14),0
            if y>328: return -7,0
            return 3,0
        if y<608:
            if x<377:
                if y<419 or y>569: return -8,14
                return (-13 if x<230 else -1),14
            if y<419: return -1,14
            return (0 if x<595 else 14),14
        if y<633: return (-8 if x<485 else 8),27
        if 243<x<365 and 640<y<655 and h<16: return 0,18
        return 0,(27 if y<750 else 26)
    if n==5:
        if y<73: return -8,0
        if y<288:
            if y<101: return (-8 if x<400 else 8),-3
            return (-13 if x<261 else -3 if x<404 else 3 if x<580 else 13),0
        if y<329: return 0,4
        if y<361: return -8,12
        if y<450: return 0,13
        if y<567: return 0,20
        if y<594: return (-8 if x<489 else 12),25
        if y<612: return (-10 if x<440 else 10),29
        if y<754: return (-15 if x<275 else -7 if x<434 else 7 if x<595 else 15),30
        return 0,29
    if n==6:
        if y<71: return -8,0
        if y<98: return -12,0
        if y<290:
            if x>521: return 12,0
            if y>249: return -7,0
            return (-14 if x<315 else 0),0
        if y<326: return -8,11
        if y<541: return (-12 if x<420 else 12),11
        if x<399: return -9,24
        if y<576: return 5,24
        if y>732: return 9,25
        return (1 if x<558 else 12 if x<674 else 18),25
    if n==7:
        if y<70: return -8,0
        if y<92: return 0,0
        if y<242: return (-13 if x<332 else 0 if x<550 else 13),0
        if y<291: return -8,3
        if y<509:
            if x<536: return -10,0
            if y>459: return 9,0
            return (2 if x<649 else 16),0
        if y<541: return -8,16
        if y<577: return (-11 if x<470 else 11),16
        if y<722: return (-17 if x<326 else -6 if x<469 else 6 if x<611 else 17),16
        if y<738: return 0,18
        return (-16 if x<560 else 17),20
    raise ValueError(n)

NUM=rb'-?(?:\d+(?:\.\d*)?|\.\d+)\s+'
# Only this PDF producer is supported. Each paint instruction is matched to the
# ordered display list from MuPDF before translation.
EVENTS=re.compile(rb'(?<!\S)(?:'
    rb'(?P<txt>(?:'+NUM+rb'){6}cm\s+BT\s.*?\sET)'
    rb'|(?P<clip>(?:'+NUM+rb'){4}re W n)'
    rb'|(?P<mark>/\w+ Do)'
    rb'|(?P<ctm>(?:'+NUM+rb'){6}cm)'
    rb'|(?P<path>(?:'+NUM+rb'){2}m\s.*?\s(?:B|f|S))'
    rb'|(?P<state>q|Q))(?=\s|$)', re.S)
PAINT={b'f':('fill-path',),b'S':('stroke-path',),b'B':('fill-path','stroke-path')}
def number(a):
    return ('%.10f'%a).rstrip('0').rstrip('.').encode('ascii') if a else b'0'

def elements(page):
    # Collapse renderer-specific hatch tiling to one entry per hatched rectangle.
    tags=page.get_bboxlog()
    if page.number: return tags
    out=[]; index=0; hatches=0
    while index<len(tags):
        before=index
        while index<len(tags) and all(round(tags[index][1][j+2]-tags[index][1][j])==72 for j in (0,1)):
            index+=3
        if index!=before:
            assert tags[index][0]=='stroke-path'
            hatches+=1
            out.append(('fill-path',tags[index][1]))
        out.append(tags[index]); index+=1
    assert hatches==33,hatches
    return out

def shift_pattern(doc,patches,dx,dy):
    offset=(dx,dy)
    if offset not in patches:
        new='H'+str(2+len(patches))
        obj=doc.get_new_xref()
        doc.update_object(obj,doc.xref_object(27))
        doc.update_stream(obj,doc.xref_stream(27))
        doc.xref_set_key(obj,'Matrix',f'[1 0 0 1 {dx/S:.10f} {841.8898-dy/S:.10f}]')
        doc.xref_set_key(26,new,f'{obj} 0 R')
        patches[offset]=new.encode()
    return patches[offset]

def apply(page,n):
    doc=page.parent
    ops=elements(page)
    patterns={}
    labels=collections.defaultdict(str)
    for s in page.get_texttrace():
        labels[s['seqno']]+=''.join(chr(c[0]) for c in s['chars'])
    marks={b'/'+k.encode():sum((PAINT[v] for v in re.findall(rb'(?<!\S)(B|f|S)(?=\s|$)',doc.xref_stream(x))),()) for x,k,_,_ in page.get_xobjects()}
    white={j["seqno"] for j in page.get_drawings() if j["color"]==(1.,1.,1.) and j["type"]=="s"}
    # In three plates, white separators were shared across heatmaps.
    # Both neighbouring edges retain the same rule at their own offset.
    edges={
        4:{247:[(-7,0),(0,0)],248:[(0,0),(7,0)],249:[(7,0),(14,0)]},
        5:{67:[(-13,0),(-3,0)],68:[(-13,0),(-3,0)],145:[(3,0),(13,0)],146:[(3,0),(13,0)],
           828:[(0,13),(0,20)],830:[(0,13),(0,20)]},
        7:{**{i:[(-17,16),(-6,16)] for i in range(2190,2196)},
           **{i:[(6,16),(17,16)] for i in range(2338,2344)}}}.get(n,{})
    assert set(edges)<=white
    data=page.read_contents()
    assert len(page.get_contents())==1
    seq=prev=txt_no=0
    texts=list(labels.values())
    stack=[]; clips=[]
    atx=aty=0.
    txns=[]; trans=[]; output=[]
    for m in EVENTS.finditer(data):
        raw=m[0]; k=m.lastgroup
        output.append(data[prev:m.start()]); prev=m.end()
        if k=='state':
            if raw==b'q': stack.append((atx,aty,tuple(clips)))
            else:
                atx,aty,old=stack.pop()
                clips=list(old)
            output.append(raw)
            continue
        if k=='ctm':
            a,b,c,d,e,f=map(float,raw.split()[:6])
            assert (a,b,c,d)==(1,0,0,1)
            atx+=e; aty+=f
            output.append(raw)
            continue
        if k=='clip':
            a,b,c,d=map(float,raw.split()[:4])
            clips.append((a+atx,b+aty,c,d))
            continue
        items={'txt':('fill-text',),'mark':marks.get(raw.split()[0]),'path':PAINT.get(raw[-1:])}[k]
        assert items and tuple(o[0] for o in ops[seq:seq+len(items)])==items,(n,seq,ops[seq],k,raw[:80])
        x0,y0,x1,y1=[a*S for a in ops[seq][1]]
        desc=texts[txt_no] if k=='txt' else ''
        txt_no+=int(k=='txt')
        dx,dy=move(n,(x0+x1)/2,(y0+y1)/2,x1-x0,y1-y0,desc)
        if b'/H1 scn' in output[-1]:
            output[-1]=output[-1].replace(b'/H1 scn',b'/'+shift_pattern(doc,patterns,dx,dy)+b' scn')
        movements=edges.get(seq,[(dx,dy)])
        # Retain active clips in the original object-local coordinates.
        # This handles side-by-side matrices sharing a single clipping box.
        local=[]
        for a,b,c,d in clips: local.append(b' '.join(map(number,(a-atx,b-aty,c,d)))+b' re W n\n')
        for dx,dy in movements:
            txns.extend((seq+k0,dx,dy) for k0 in range(len(items)))
            trans.append((seq,k,desc,[round(p,3) for p in (x0,y0,x1,y1)],dx,dy))
            output.append(b'q 1 0 0 1 '+number(dx/S)+b' '+number(-dy/S)+b' cm\n'+b''.join(local)+raw+b'\nQ\n')
        seq+=len(items)
    assert not stack and not clips and seq==len(ops),(n,len(stack),clips,seq,len(ops))
    output.append(data[prev:])
    doc.update_stream(page.get_contents()[0],b''.join(output),compress=True)
    return txns,trans

def glyphs(p):
    return [(s['font'],round(s['size'],5),s['color'],c[0],c[1]) for s in p.get_texttrace() for c in s['chars']]

def verify(before,after,shifts):
    assert len(before)==len(after)==7
    stats=[]
    for n,(old,new,t) in enumerate(zip(before,after,shifts),1):
        assert old.rect==new.rect and glyphs(old)==glyphs(new)
        a,b=elements(old),elements(new)
        assert len(b)==len(t) and {i for i,x,y in t}==set(range(len(a)))
        errors=[]
        for (kb,bb),(i,x,y) in zip(b,t):
            ka,ba=a[i]
            assert ka==kb
            errors.extend(abs(v-u-d/S) for u,v,d in zip(ba,bb,(x,y,x,y)))
        d=max(errors)
        assert d<0.01,(n,d)
        th=CAPS[n-1]/S
        assert old.get_text(clip=fitz.Rect(0,th,old.rect.width,old.rect.height))==new.get_text(clip=fitz.Rect(0,th+CAP_OFFSET[n-1]/S,new.rect.width,new.rect.height)),n
        stats.append(dict(figure=f'S{n}',glyphs_before_caption_reflow=len(glyphs(old)),painted_elements=len(a),white_separator_extensions=len(b)-len(a),minimum_font_pt=round(min(s['size'] for s in new.get_texttrace()),3),max_shift_residual_pt=round(d,6),caption_text_verified=True))
    return stats

# Caption-only typesetting. The source PDF uses embedded Arial Type 0 fonts
# with Identity-H mapping. Retain its faces, glyphs and first baseline.
CAPTION_TEXT = re.compile(rb'BT\s*/F[12]\s+9\s+Tf\s+0\s+0\s+Td\s+\[.*?\]\s*TJ\s+ET', re.S)

def caption_runs(page):
    return [run for run in page.get_texttrace()
            if run['bbox'][1] > 555 and abs(run['size']-9) < 1e-4
            and run['font'] in ('ArialMT','Arial-BoldMT')]

def read_words(page):
    runs = caption_runs(page)
    words = []
    for r in runs:
        key = 'F2' if r['font']=='Arial-BoldMT' else 'F1'
        chars = r['chars']
        txt = ''.join(chr(c[0]) for c in chars)
        for m in re.finditer(r'\S+', txt):
            part = chars[m.start():m.end()]
            words.append((m[0], key, 0.009*sum(round((c[3][2]-c[3][0])/0.009) for c in part)))
    return words

def paragraph_lines(words,width):
    # Balanced interword spacing with an unexpanded last line. Forbid dangling
    # panel letters, comparison operators and detached percentage signs.
    n=len(words)
    costs=[float('inf')]*n+[0.]
    nextword=[None]*n
    for i in range(n-1,-1,-1):
        length=0.
        for j in range(i,n):
            length += words[j][2]
            gaps=j-i
            if length+1.60*gaps>width: break
            if j==n-1:
                extent=length+2.5*gaps
                if extent>width: continue
                cost=45*max(0.,0.42-extent/width)**2+(20 if gaps<5 else 0)
            else:
                if not gaps:continue
                gap=(width-length)/gaps
                if gap>5.9:continue
                if re.fullmatch(r'[a-e],|[=<>≤≥±−+]|Fig\.|Supplementary|Figure|Table',words[j][0]):continue
                if words[j+1][0] in ('=',')',',','.','%'):continue
                cost=((gap-2.56)*(1.8 if gap<2.4 else 1.0))**2+0.065
                if re.fullmatch(r'\d+',words[j][0]):cost+=0.26
                if words[j][0].endswith(('.','?')):cost-=0.04
            if cost+costs[j+1]<costs[i]:
                costs[i]=cost+costs[j+1]
                nextword[i]=j+1
    i=0
    while i<n:
        j=nextword[i]
        if j is None:raise ValueError('No feasible caption line break')
        yield words[i:j]
        i=j

def align_caption(page):
    words=read_words(page)
    runs=caption_runs(page)
    stream=page.read_contents()
    matches=list(CAPTION_TEXT.finditer(stream))
    assert len(runs)==len(matches)
    assert words[0][0]=='Supplementary'
    left=runs[0]['chars'][0][2][0]
    width=page.rect.width-2*left
    baseline=runs[0]['chars'][0][2][1]
    rows=list(paragraph_lines(words,width))
    assert baseline+(len(rows)-1)*11.7<page.rect.height-24
    out=[]
    # Emit one selectable text run at each change of weight. All coordinates
    # below are relative to the original first caption text matrix.
    for idx,row in enumerate(rows):
        out.append(b'BT')
        gap=(width-sum(x[2] for x in row))/(len(row)-1) if idx+1<len(rows) else 2.5
        x=0.
        for t,(word,face,length) in enumerate(row):
            if not t or row[t-1][1]!=face:
                if t:out.append(b'] TJ')
                out.append(b'/'+face.encode()+b' 9 Tf 1 0 0 1 '+number(x)+b' '+number(-11.7*idx)+b' Tm [')
            out.append(b'<'+word.encode('utf-16-be').hex().encode()+b'>')
            if t+1<len(row):
                out.append(b'<0020> '+number((2.502-gap)*1000/9))
            x+=length+gap
        out.append(b'] TJ')
        out.append(b'ET')
    block=b'\n'.join(out)
    first=matches[0].start()
    revised=CAPTION_TEXT.sub(lambda m:block if m.start()==first else b'',stream)
    page.parent.update_stream(page.get_contents()[0],revised,compress=True)
    return len(rows)

def verify_caption(old,new,rows):
    a=read_words(old)
    b=read_words(new)
    assert [(q,r) for q,r,_ in a]==[(q,r) for q,r,_ in b], ('caption text',new.number+1)
    orig=caption_runs(old)[0]
    x0=orig['chars'][0][2][0]
    y0=orig['chars'][0][2][1]
    top=y0-10.0
    clip=fitz.Rect(0,0,old.rect.width,top)
    assert old.get_pixmap(clip=clip,dpi=300).digest==new.get_pixmap(clip=clip,dpi=300).digest
    lines=collections.defaultdict(list)
    for r in caption_runs(new):
        for c in r['chars']:
            if c[0]!=32:lines[round(c[2][1],3)].append(c)
    assert len(lines)==rows
    rights=[]; lefts=[]; gaps=[]
    for i,(y,cs) in enumerate(lines.items()):
        assert abs(y-y0-i*11.7)<.01
        lefts.append(abs(cs[0][2][0]-x0))
        if i<rows-1:rights.append(abs(new.rect.width-x0-cs[-1][3][2]))
        gaps.extend(b[3][0]-a[3][2] for a,b in zip(cs,cs[1:]) if b[3][0]-a[3][2]>1.0)
    assert max(lefts+rights)<.07,(new.number+1,max(lefts),max(rights))
    original_words=' '.join(word for word,_,_ in a)
    assert original_words==' '.join(new.get_text(clip=fitz.Rect(0,top,new.rect.width,new.rect.height)).split())
    return dict(aligned_lines=rows-1,caption_leading_pt=11.7,caption_word_count=len(a),
        max_edge_error_pt=round(max(lefts+rights),4),gap_range_pt=[round(min(gaps),3),round(max(gaps),3)],
        panel_pixels_identical_at_300dpi=True,final_line_left_aligned=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--qa',type=Path)
    args=parser.parse_args()
    src=args.source.read_bytes()
    if hashlib.sha256(src).hexdigest()!=DIGEST: raise ValueError('Input differs from frozen original')
    if args.output.resolve()==args.source.resolve(): raise ValueError('Choose a new output path')
    if args.qa: args.qa.mkdir(exist_ok=True,parents=True)
    with fitz.open(stream=src,filetype='pdf') as old,fitz.open(stream=src,filetype='pdf') as work:
        shifts=[]
        for n,page in enumerate(work,1):
            t,ops=apply(page,n)
            shifts.append(t)
            if args.qa:
                (args.qa/f'S{n}_translations.json').write_text(json.dumps(ops,ensure_ascii=False),encoding='utf-8')
        content=work.tobytes(deflate=True,garbage=4,no_new_id=True)
        with fitz.open(stream=content,filetype='pdf') as new:
            stats=verify(old,new,shifts)
            with fitz.open(stream=content,filetype='pdf') as revised:
                counts=[align_caption(page) for page in revised]
                final=revised.tobytes(deflate=True,garbage=4,no_new_id=True)
            with fitz.open(stream=final,filetype='pdf') as finished:
                for i,(a,b) in enumerate(zip(new,finished)):
                    stats[i].update(verify_caption(a,b,counts[i]))
                    print(i+1,counts[i],stats[i]['max_edge_error_pt'],stats[i]['gap_range_pt'])
                    if args.qa:
                        b.get_pixmap(matrix=fitz.Matrix(S,S)).save(args.qa/f'S{i+1}.png')
            args.output.parent.mkdir(exist_ok=True,parents=True)
            args.output.write_bytes(final)
            if args.qa:
                (args.qa/'verification.json').write_text(json.dumps(stats,indent=2),encoding='utf-8')
            print('7/7 pages. All caption words and styles preserved. All panels identical at 300 dpi.')
if __name__=='__main__': main()
