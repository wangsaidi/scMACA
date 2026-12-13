"""Apply the S5/S7/S8 extension to the eight-study-table workbook.

Usage: python apply_revision.py <unextended-workbook.xlsx> <output.xlsx>
Requires only Python 3.10+ and the adjacent table_parts.zip. The package contains
an empty native layout for pre-existing cells and the frozen additional results.
The input must be the matching unextended study workbook or the corresponding
output from paper/tables/build.py. A second application fails explicitly.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape
from zipfile import ZipFile

ROOT=Path(__file__).resolve().parent
NS='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
SHEETS={f'xl/worksheets/sheet{i}.xml':n for i,n in enumerate((26,33,14,17,19,28,33,28),1)}
TOKEN=re.compile(rb'@@(c[A-FG][0-9]+)@@')
def require(ok,msg):
    if not ok:raise ValueError(msg)
def collect(z,name,last):
    parts=ET.fromstring(z.read(name))
    found={}
    for cell in parts.iter(NS+'c'):
        ref=cell.get('r')
        if int(ref[1:])>last: continue
        formula=cell.findtext(NS+'f') or ''
        kind=cell.get('t','n')
        if kind=='inlineStr':
            val=''.join(x.text or '' for x in cell.iter(NS+'t'))
            kind='str'
        else:val=cell.findtext(NS+'v')
        require(kind in ('str','n') and ref not in found and val is not None,f'Unsupported input at {name} {ref}')
        found[ref]=(kind,formula,val)
    return found
def signature(rows):
    canonical=[(k,typ,f,v if typ=='str' else format(float(v),'.12g')) for k,(typ,f,v) in sorted(rows.items())]
    return hashlib.sha256(json.dumps(canonical,ensure_ascii=True).encode()).hexdigest()
def apply(src,dst):
    src=Path(src).resolve()
    dst=Path(dst).resolve()
    require(src!=dst,'Use a different output path so that the source remains available.')
    dst.parent.mkdir(parents=True,exist_ok=True)
    require(hashlib.sha256((ROOT / 'table_parts.zip').read_bytes()).hexdigest() == 'e2bb625391a9283015cd51be8596d7115440771689dc47da4cc3ab4c93527446', 'Unexpected table extension archive')
    with ZipFile(src) as base,ZipFile(ROOT/'table_parts.zip') as bundle:
        ids=json.loads(bundle.read('inputs.json'))
        require(base.testzip() is None and bundle.testzip() is None,'Invalid archive')
        names=[i.get('name') for i in ET.fromstring(base.read('xl/workbook.xml')).iter(NS+'sheet')]
        require(names==[f'S{i}' for i in range(1,9)],'This revision requires exactly S1 to S8 in order.')
        original={}
        buffer=io.BytesIO()
        with ZipFile(buffer,'w') as dest:
            for item in bundle.infolist():
                name=item.filename
                if name=='inputs.json':continue
                raw=bundle.read(item)
                if name in SHEETS:
                    old=collect(base,name,1048576)
                    require(signature(old) in ids[name],f'Study records, formulas or row counts differ in {name}')
                    original[name]=old
                    def insert(match):
                        ref=match[1][1:].decode()
                        typ,formula,val=old[ref]
                        return escape(val).encode('utf-8')
                    raw=TOKEN.sub(insert,raw)
                    require(b'@@c' not in raw,'Unresolved table cell')
                dest.writestr(item,raw)
    with ZipFile(buffer) as z:
        require(z.testzip() is None,'Verification of output archive failed')
        for name,last in SHEETS.items():
            require(collect(z,name,last)==original[name],f'Changed source data in {name}')
        for k,address in [(7,'C41'),(8,'C50'),(8,'C56')]:
            vals=collect(z,f'xl/worksheets/sheet{k}.xml',100)
            require(math.isfinite(float(vals[address][-1])),f'Invalid cached value in S{k}!{address}')
    with NamedTemporaryFile(dir=dst.parent,delete=False) as temp:
        temp.write(buffer.getvalue())
        t=Path(temp.name)
    try:t.replace(dst)
    finally:t.unlink(missing_ok=True)
    print(f'Added S5, S7 and S8 sections to {dst.name}. Original values and formulas verified.')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    apply(args.input,args.output)
