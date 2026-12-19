"""Reflow approved main plates without refitting, chart reconstruction, or resampling.
Run with Python, PyMuPDF, Pillow and numpy. See README for inputs. All positions
are expressed in a 1260-unit frame (7 units/mm) and snapped to the 600 dpi grid.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
import pymupdf as f


ASSETS = Path(__file__).resolve().parents[2] / "release_assets" / "final_layout"


def original(i):
    return ASSETS / f"Figure_{i}.pdf"


def source(i):
 doc=f.open(original(i))
 if i==3:
  # Omit the single grey separator touching the query square, before
  # separating the two coordinate systems. The square is its own untouched path.
  a=b'244.062992 121.748031 m\n244.062992 23.527559 l'
  # The object number depends on the PDF writer, not on the geometry.
  k, = [ref for ref in range(1, doc.xref_length())
        if doc.xref_is_stream(ref) and a in doc.xref_stream(ref)]
  t=doc.xref_stream(k)
  assert t.count(a)==1
  assert t.count(a+b'\n\nS')==1
  doc.update_stream(k,t.replace(a+b'\n\nS',a+b'\n\nn'))
 return doc
def artwork(i, doc):
    if i == 3:
        q = doc[0].get_pixmap(dpi=600, alpha=False)
        return Image.frombytes("RGB", (q.width, q.height), q.samples)
    with Image.open(ASSETS / f"Figure_{i}.png") as figure:
        return figure.convert("RGB")


def design(i):
 tiles=[]
 def B(x,y,X,Y,dx,dy,reason=''):
  tiles.append((x,y,X,Y,dx,dy,reason))
 def R(y,Y,dy,*cols):
  x=0
  for X,dx,*alt in cols or [(1260,0)]:
   B(x,y,X,Y,dx,alt[0] if alt else dy,alt[1] if len(alt)>1 else '');x=X
  assert x==1260
 def O(x,y,X,Y,reason):B(x,y,X,Y,0,None,reason)
 if i==2:
  R(0,35,3)
  B(0,35,554,77,0,11);B(0,77,240,112,0,11);O(240,77,554,112,'2a. Shared axes and N=9,531')
  B(0,112,205,331,-7,11);B(205,112,375,331,0,11);B(375,112,554,331,7,11)
  B(554,35,589,331,0,11);B(589,35,1092,77,0,11);B(1092,35,1260,77,17,11);B(589,77,1260,331,0,11)
  R(331,343,22);R(343,374,31)
  R(374,513,39)
  R(513,520,50)
  R(520,543,55)
  R(543,568,60);R(568,657,69)
  R(657,668,74);R(668,714,77);R(714,721.6,80);R(721.6,756,85)
  R(756,769,95);R(769,796,107)
  R(796,827,118);R(827,907,124);R(907,919,132);R(919,1034,135)
  R(1034,1059,139);R(1059,1069,144);R(1069,9999,151)
 if i==3:
  R(0,35,4)
  # More room on each side of the cross-assay divider.
  B(0,35,355,234,0,12)
  O(0,234,355,260,'3a. Shared global PCA axes')
  B(0,260,355,349,0,17);B(0,349,355,372,0,24)
  B(355,35,823,218,-20,12);B(823,35,835,218,-8,12);B(835,35,1260,218,4,12)
  B(355,218,1260,231,0,17);B(355,231,1260,256,0,25);B(355,256,1260,372,0,31)
  R(372,384,43);R(384,412,54)
  R(412,438,66,(288,-22),(570,46),(668,0),(900,0),(1260,54))
  R(438,600,66,(271,-22),(560,46),(668,0),(840,-9),(985,20),(1260,56))
  R(600,610,71);R(610,639,74)
  R(639,665,86,(545,0),(1260,0,None,'3b. Identical inputs for both modes and seed order for dots and means'))
  R(665,671,89);R(671,689,95);R(689,696,97)
  R(696,853,104,(316,-28),(625,28),(947,-28),(1260,28))
  R(853,872,108,(316,-28),(625,28),(947,-28),(1260,28))
  R(872,916,115,(316,-28),(625,28),(947,-28),(1260,28))
  R(916,933,121);R(933,961,130)
  R(961,1144,140,(275,8),(497,-90),(606,-65),(718,-40),(830,-15),(943,10),(1054,35),(1260,60))
  R(1144,9999,149)
 if i==4:
  R(0,34,4)
  # Separate tick labels on the input-PC plots and centre the PC1 labels.
  B(0,34,555,60,70,13)
  # The second map now carries its own ordinate. Split just below it.
  B(0,60,242,235,-19,17);B(242,60,268,208,20,17)
  B(242,208,268,235,-19,17);B(268,60,424,235,20,17)
  B(424,60,555,245,-214,33)
  B(0,235,424,275,0,38);B(424,245,555,275,0,38)
  B(555,34,1260,59,145,13)
  B(555,59,900,80,-29,19);B(900,59,1260,80,47,19)
  for l,r,dx in [(555,774.2,-42),(774.2,895,-16),(895,1035,24),(1035,1260,50)]:
   B(l,80,r,228,dx,23)
  B(555,228,1260,245.1,9,29);B(555,245.1,1260,275,87,38)
  R(275,302,52,(540,65),(1260,148))
  R(302,325,60,(281,-11),(540,10),(810,-35),(1030,-14),(1260,6))
  B(0,325,281,477,-11,64);B(281,325,540,477,10,64)
  B(0,477,540,494,0,69);B(0,494,540,523,0,77)
  B(540,325,810,484,-35,64);B(810,325,1030,484,-14,64);B(1030,325,1260,484,6,64)
  B(540,484,1260,523,49,77)
  R(523,534,87);R(534,565,99);R(565,590,109);R(590,760,112)
  R(760,778,119);R(778,804,125,(640,353),(1260,0,None,'4b. The same naive CD20+ B nucleus from donor 6 and input PCs 1 and 2'))
  R(804,839,141)
  R(839,978,149,(300,-21),(560,21),(1260,0))
  R(978,995,156);B(0,995,300,1014,-21,162);B(300,995,560,1014,21,162);B(0,1014,560,1043,0,164);B(560,995,1260,1043,0,164)
  R(1043,1068,179,(950,0),(1260,0,None,'4b. Ten donors, seed 1'))
  R(1068,1088,158,(688,0,None,'4b. 693 B-lineage nuclei and 5,049 paired nuclei'),(1260,0))
  R(1088,1093,167);R(1093,1123,174);R(1123,1143,180);R(1143,9999,183)
 if i==5:
  R(0,32,4);R(32,42,7);R(42,61,14,(300,-9),(532,-4),(770,0),(995,4),(1260,9))
  B(0,61,35,250,0,32)
  for l,r,dx in [(35,289,-9),(289,523,-4),(523,757,0),(757,990,4),(990,1260,9)]:
   B(l,61,r,138,dx,18);B(l,138,r,250,dx,46)
  R(250,278,51);R(278,311,63);R(311,323,65);R(323,349,71)
  R(349,500,77);R(500,528,82);R(528,556,94)
  O(0,556,1260,574,'5c. Full scMACA for donor 40 and four RNA representations across 9,737 T cells')
  R(574,583,80)
  B(0,583,698,729.3,0,84);B(0,729.3,698,798.9,0,92);B(0,798.9,698,843,0,99)
  B(698,583,733,843,-4,87);B(733,583,1260,843,0,87)
  R(843,880,98);R(880,888,101);R(888,908,109)
  R(908,926,116);R(926,1108,121)
  R(1108,1134,126)
  R(1134,9999,133,(535,0,None,'5d. Solid lines mark mean bias. Donor 40 is the example in c.'),(1260,0))
 if i==6:
  R(0,36,4);R(36,51,6);R(51,77,13);R(77,96,20);R(96,309,25)
  R(309,345,28)
  R(345,382,43);R(382,395,45);R(395,421,52)
  R(421,444,60);R(444,616,66);R(616,637,71);R(637,665,76)
  R(665,698,89);R(698,712,91);R(712,737,98)
  R(737,756,102);R(756,777,106);R(777,893,112)
  R(893,918,122);R(918,941,126)
  R(941,965,132,(362,0),(505,110),(625,173),(855,238),(1260,0,None,'6c. Neighbours ordered by distance in the strips'))
  R(965,991,146);R(991,1144,151);R(1144,9999,157)
 return tiles

def make(i, main, meta):
 doc=source(i);src=artwork(i,doc);width,h=src.size
 a=np.asarray(src); ink=np.any(a!=255,axis=2);u=width/1260
 px=lambda x:round(x*u)
 tiles=design(i);H=h+px(tiles[-1][5]);canvas=np.full((H,width,3),255,np.uint8)
 check=np.zeros(ink.shape,dtype='uint8');rects=[];issues=[];notes=[];omitted=0;added=0
 for x,y,X,Y,dx,dy,n in tiles:
  x1,y1,x2,y2=px(x),px(y),px(X),min(h,px(Y));check[y1:y2,x1:x2]+=1
  if dy is None:
   notes.append(n);omitted+=int(ink[y1:y2,x1:x2].sum());continue
  ex=px(dx);ey=px(dy)
  cut1=ink[y1:y2,x1-1]&ink[y1:y2,x1] if x1>0 else []
  cut2=ink[y1-1,x1:x2]&ink[y1,x1:x2] if y1>0 else []
  # A shared edge within one translation does not split a mark.
  same_left = any(q[2] == x and q[1] <= y and Y <= q[3] and tuple(q[4:6]) == (dx,dy) for q in tiles)
  if np.any(cut1) and not same_left:issues.append(('X',x,y,Y,int(np.sum(cut1))))
  if np.any(cut2):
   xp=np.where(cut2)[0]+x1
   if i==2 and min(xp)>=px(957) and max(xp)<=px(961):
    ey0=next(e for l,t,r,b,_,e,*_more in rects if b==y1 and l<=xp[0]<r)
    if ey0<ey:
     canvas[y1+ey0:y1+ey,xp]=a[y1,xp]
     added+=len(xp)*(ey-ey0)
     rects.append((int(xp[0])-4,y1,int(xp[-1])+5,y1+1,0,ey0,ey-ey0))
   else:issues.append(('Y',x,y,X,[round(min(xp)/u,1),round(max(xp)/u,1)],int(len(xp))))
  ox=max(x1,-ex);ox2=min(x2,width-ex);oy=y1;oy2=y2
  part=a[oy:oy2,ox:ox2];dst=canvas[oy+ey:oy2+ey,ox+ex:ox2+ex]
  mask=ink[oy:oy2,ox:ox2]
  if not np.any(mask):continue
  if np.any(dst[mask]!=255):issues.append(('Overlap',x,y))
  dst[mask]=part[mask]
  rects.append((ox,oy,ox2,oy2,ex,ey))
 assert check.min()==check.max()==1
 # Vertically contiguous module edges may touch only under identical translation.
 offsets=np.zeros(ink.shape,dtype='int16')
 for index,(x,y,X,Y,dx,dy,n) in enumerate(tiles):
  offsets[px(y):px(Y),px(x):px(X)]=1+list(dict.fromkeys((r[4],r[5]) for r in tiles)).index((dx,dy))
 for dim in (0,1):
  a1=np.swapaxes(ink,0,dim);a2=np.swapaxes(offsets,0,dim)
  cross=(a2[1:]!=a2[:-1])&a1[1:]&a1[:-1]
  if i==2 and dim==0:cross[:,px(957):px(961)]=False
  if np.any(cross):issues.append(('severed mark',dim,int(cross.sum())))
 nonwhite=int((np.any(canvas!=255,axis=2)).sum());before=int(ink.sum())
 if nonwhite!=before-omitted+added:issues.append(('loss',nonwhite-(before-omitted+added)))
 print(i,'added mm',round((H-h)*25.4/600,1),'issues',issues,flush=True)
 new=Image.fromarray(canvas)
 assert not issues
 new.save(main/f'Figure_{i}.png',dpi=(600,600),compress_level=5)
 stats=dict(plate=i,source_sha256=hashlib.sha256(original(i).read_bytes()).hexdigest(),size_px=[width,H],original_size_px=[width,h],added_height_mm=round((H-h)*25.4/600,2),placed_groups=len(rects),ink_before=before,ink_after=nonwhite,ink_removed_notes=omitted,ink_added_divider=added,notes_in_caption=notes,issues=issues,translations_px=rects)
 (meta/f'Figure_{i}.json').write_text(json.dumps(stats,indent=2))
