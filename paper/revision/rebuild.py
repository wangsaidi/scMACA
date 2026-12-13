"""Rebuild the three added blocks from frozen records and the verified layout."""
from pathlib import Path
import argparse
import json
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED
from lxml import etree as ET
from derive import RANKS, REPORT, BUNDLE, PROTOCOL, RECEIPT, bcell, partner, parameters, digest
import assemble

HERE=Path(__file__).resolve().parent
NS='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'

def fill_template(data,root,template):
    layout=json.loads(template.read_bytes())
    values={'S5':{},'S7':{},'S8':{}}
    for i,r in enumerate(data['S5']):
        values['S5'][30+i]={'D':10,'E':600,'F':5000}
    for i,entry in enumerate(data['S7']):
        for j,label in enumerate(['B15','no_partner','conditional','donor_rate']):
            values['S7'][39+i*4+j]={k:q[label] for k,q in zip('CDEF',entry['rows'])}
    for i,r in enumerate(data['S8']['arms']):
        values['S8'][36+i]=dict(zip('CDEF',r[2:]))
    for i,r in enumerate(data['S8']['contrasts']):
        values['S8'][46+i]=dict(zip('CDEF',r[3:]))
    with ZipFile(root/'table_parts.zip','w',ZIP_DEFLATED) as bundle:
        for sn,rows in layout.items():
            sheet=ET.Element(NS+'worksheet',nsmap={'x':NS[1:-1]})
            raw=ET.SubElement(sheet,NS+'sheetData')
            for record in rows:
                row=ET.fromstring(record.pop('native').encode())
                idx=record['row']
                for c in row:
                    if c.get('t')=='n':
                        value=c.find(NS+'v')
                        assert value.text=='__number__'
                        value.text=str(values[sn][idx][c.get('r')[0]])
                if sn=='S5' and idx>=30:
                    assert row[1].findtext(NS+'v')==data['S5'][idx-30][1]
                    assert row[2].findtext(NS+'v')==data['S5'][idx-30][2]
                raw.append(row)
            bundle.writestr(f'xl/worksheets/sheet{sn[1:]}.xml',ET.tostring(sheet))
    (root/'layout.json').write_text(json.dumps(layout),encoding='utf8')
    (root/'measures.json').write_text(json.dumps(data),encoding='utf8')

def run():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs','--analysis',dest='analysis',type=Path,required=True)
    ap.add_argument('--base',type=Path,help='Original revision-specific workbook, without the three additions')
    ap.add_argument('--out',type=Path,required=True,help='Fresh output directory')
    ap.add_argument('--layout',type=Path,help='External layout_frozen.json from the same archive')
    a=ap.parse_args()
    layout=a.layout or a.analysis.parent/'layout_frozen.json'
    if not __debug__: raise RuntimeError('Do not disable validation assertions')
    base=a.base or a.analysis/'base.xlsx'
    expected=json.loads((HERE/'input_hashes.json').read_bytes())
    for key,h in expected.items():
        path=base if key=='base' else a.analysis/key
        if digest(path)!=h: raise ValueError(f'Input mismatch for {key}')
    a.out.mkdir(parents=True,exist_ok=True)
    name='scMACA_Supplementary_Tables.xlsx'
    out=a.out/name
    if out.exists(): raise FileExistsError(out)
    data=dict(S5=parameters(a.analysis),S7=bcell(a.analysis/RANKS,a.out),S8=partner(a.analysis/REPORT,a.out))
    with TemporaryDirectory(dir=a.out) as temp:
        root=Path(temp)
        fill_template(data,root,layout)
        assemble.here=root
        try:
            assemble.assemble(base,root/name)
            assemble.check(base,root/name)
            (root/name).replace(out)
        finally:
            assemble.here=HERE
if __name__=='__main__':run()
