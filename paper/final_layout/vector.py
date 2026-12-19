"""Replay only in-frame vector objects for each translated module."""
import json
import pymupdf as f
from layout import source
m=f.mupdf
def unicode_map(doc,src):
 # The PDF graphics device preserves glyphs but some embedded Arial subsets
 # lack a Unicode map after export. Recover the exact map from the source.
 mapping={False:{},True:{}}
 for s in src.get_texttrace():
  g=mapping['Bold' in s['font']]
  for c,j,*_ in s['chars']:
   if j<0 or c in (65533,):continue
   if j in g and g[j]!=c:assert chr(c).isspace() and chr(g[j]).isspace(),(j,g[j],c)
   g[j]=c
 for ref,_,kind,font,*_ in doc[0].get_fonts():
  assert kind=='Type0'
  g=sorted(mapping['Bold' in font].items())
  cm='/CIDInit /ProcSet findresource begin\n12 dict begin\nbegincmap\n/CIDSystemInfo << /Registry (Adobe) /Ordering (UCS) /Supplement 0 >> def\n/CMapName /Adobe-Identity-UCS def\n/CMapType 2 def\n1 begincodespacerange\n<0000> <FFFF>\nendcodespacerange\n'
  for a in range(0,len(g),80):
   gg=g[a:a+80]
   cm+=f'{len(gg)} beginbfchar\n'+''.join(f'<{j:04X}> <{chr(c).encode("utf-16-be").hex()}>\n' for j,c in gg)+'endbfchar\n'
  cm+='endcmap\nCMapName currentdict /CMap defineresource pop\nend\nend'
  nr=doc.get_new_xref();doc.update_object(nr,'<<>>');doc.update_stream(nr,cm.encode('ascii'));doc.xref_set_key(ref,'ToUnicode',f'{nr} 0 R')
def vectors(i, local, meta):
 data=json.loads((meta/f'Figure_{i}.json').read_text());doc=source(i);q=doc[0]
 dl=q.get_displaylist();sheet=f.Rect(q.rect);sheet.y1+=(data['size_px'][1]-data['original_size_px'][1])*0.12
 fname=local/f'Figure_{i}.pdf'
 w=f.DocumentWriter(str(fname),'compress=yes,compress-fonts=yes,garbage=deduplicate')
 dev=w.begin_page(sheet);dev.device=dev.this;s=.12
 # Preserve empty gutters when blocks move into another block's unused margin.
 gaps=[]
 for l,t,r,b,ex,ey,*stretch in data['translations_px']:
  if i==4 and l==round(424*4252/1260) and ex<0:
   t=round(222*4252/1260);l=round(440*4252/1260)
  if i==4 and l==round(688*4252/1260) and ey==round(158*4252/1260):
   l=round(820*4252/1260)
  src=f.Rect(l*s,t*s,r*s,b*s)&q.rect
  target=src+(ex*s,ey*s,ex*s,(ey+(stretch[0]-1 if stretch else 0))*s)
  if i==2 and stretch:
   # Bridge only the inter-row gap in the baseline separator. Stretching
   # a clipped PDF page can create hidden, page-spanning strokes.
   gaps.append(target)
   continue
  mat=f.Matrix(1,0,0,1,ex*s,ey*s) if not stretch else src.torect(target)
  path=m.fz_new_path();m.fz_rectto(path,*target)
  m.fz_clip_path(dev.device,path,0,f.JM_matrix_from_py(f.Identity),f.JM_rect_from_py(target))
  dl.run(dev,mat,target)
  m.fz_pop_clip(dev.device)
 w.end_page();w.close()
 if gaps:
  x=137*72/25.4
  with f.open(stream=fname.read_bytes(), filetype='pdf') as seams:
   page=seams[0]
   for gap in gaps:
    assert gap.x0<x<gap.x1
    page.draw_line((x,gap.y0),(x,gap.y1),width=.46,color=(204/255,216/255,215/255))
   fname.write_bytes(seams.tobytes(garbage=4,deflate=True,no_new_id=True))
 if i in (3,4):
  tmp=f.open(stream=fname.read_bytes(),filetype='pdf');unicode_map(tmp,q);fname.write_bytes(tmp.tobytes(garbage=4,deflate=True));tmp.close()
 d=f.open(fname);p=d[0]
 print(i,round(fname.stat().st_size/1024),len(p.get_text()),len(p.get_fonts()),len(p.get_images()),flush=True)
 if p.get_images() or not p.get_fonts():
  raise ValueError(f"Lost vector content in Figure {i}")
 d.close()
 doc.close()
