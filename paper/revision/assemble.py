"""Restore the original Excel template formatting and print breaks after adding the new result blocks."""
from pathlib import Path
import re,json,math,openpyxl
from zipfile import ZipFile
from lxml import etree as E
from hashlib import sha256
here=Path(__file__).resolve().parent
ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
def xml(root):return E.tostring(root,xml_declaration=True,encoding='UTF-8',standalone=True)
def assemble(base,out):
    assert base.resolve()!=out.resolve()
    layout=json.loads((here/'layout.json').read_bytes())
    updates={}
    with ZipFile(base) as source, ZipFile(here/'table_parts.zip') as extra:
        workbook=E.fromstring(source.read('xl/workbook.xml'))
        for sn,ext in layout.items():
            name=f'xl/worksheets/sheet{sn[1:]}.xml'
            sheet=E.fromstring(source.read(name))
            exported=E.fromstring(extra.read(name))
            old=sheet.find(ns+'sheetData')
            news={int(r.get('r')):r for r in exported.find(ns+'sheetData')}
            oldend=int(old[-1].get('r'))
            assert oldend+2==ext[0]['row']
            merges=sheet.find(ns+'mergeCells')
            prev=oldend
            for block in ext:
                num=block['row']
                if num>prev+1:E.SubElement(old,ns+'row',r=str(num-1),ht='8',customHeight='1')
                prev=num
                new=news[num]
                new.set('ht',str(block['height']))
                if block['merged']:
                    for c in list(new)[1:]:
                        assert c.find(ns+'v') is None
                        new.remove(c)
                    E.SubElement(merges,ns+'mergeCell',ref=f'A{num}:F{num}')
                assert len(new)==len(block['styles'])
                for c,style in zip(new,block['styles']):
                    assert c.get('t') in ('str','n',None)
                    c.set('s',str(style))
                    assert c.find(ns+'v') is not None
                    if c.get('t')=='str':
                        text=c.findtext(ns+'v')
                        c.remove(c.find(ns+'v'))
                        c.set('t','inlineStr')
                        E.SubElement(E.SubElement(c,ns+'is'),ns+'t').text=text
                old.append(new)
            merges.set('count',str(len(merges)))
            sheet.find(ns+'dimension').set('ref',f'A1:F{prev}')
            setup=sheet.find(ns+'pageSetup')
            setup.set('paperSize','8')
            if sn=='S5':
                sheet.find(ns+'sheetPr').find(ns+'pageSetUpPr').set('fitToPage','0')
                setup.attrib.pop('fitToWidth',None)
                setup.attrib.pop('fitToHeight',None)
                setup.set('orientation','portrait')
                setup.set('scale','94')
            else:
                sheet.find(ns+'sheetPr').find(ns+'pageSetUpPr').set('fitToPage','0')
                setup.attrib.pop('fitToWidth',None)
                setup.attrib.pop('fitToHeight',None)
                setup.set('scale','94')
                breaks=E.SubElement(sheet,ns+'rowBreaks',count='1',manualBreakCount='1')
                E.SubElement(breaks,ns+'brk',id=str(oldend),min='0',max='16383',man='1')
            for rng in workbook.find(ns+'definedNames'):
                if rng.get('localSheetId')==str(int(sn[1:])-1):
                    if rng.get('name')=='_xlnm.Print_Area':rng.text=f"'{sn}'!$A$1:$F$"+str(prev)
                    if rng.get('name')=='_xlnm.Print_Titles' and sn!='S5': rng.text=f"'{sn}'!$1:$1"
            updates[name]=xml(sheet)
        updates['xl/workbook.xml']=xml(workbook)
        with ZipFile(out,'w') as z:
            for meta in source.infolist():z.writestr(meta,updates[meta.filename] if meta.filename in updates else source.read(meta.filename))
    with ZipFile(base) as a,ZipFile(out) as b:
        assert b.testzip() is None
        assert set(a.namelist())==set(b.namelist())
        for entry in a.namelist():
            if entry not in updates:assert a.read(entry)==b.read(entry)

def check(base,out):
    before=openpyxl.load_workbook(base)
    final=openpyxl.load_workbook(out)
    cached=openpyxl.load_workbook(out,data_only=True)
    measures=json.loads((here/'measures.json').read_bytes())
    assert before.sheetnames==final.sheetnames==['S'+str(i+1) for i in range(8)]
    for s in before:
        t=final[s.title]
        assert s.freeze_panes==t.freeze_panes and s.auto_filter.ref==t.auto_filter.ref
        for row in s:
            for c in row:assert c.value==t[c.coordinate].value and c._style==t[c.coordinate]._style
        for row in cached[s.title].rows:
            for c in row:
                assert c.data_type!='e' and not re.search(r'(?i)[a-z]:[\\/]|/(?:home|users)/',str(c.value))
                if t[c.coordinate].data_type=='f':assert c.value is not None
    s=cached['S7']
    for i,r in enumerate(measures['S7']):
        for j,e in enumerate(r['rows']):
            for k,metric in enumerate(['B15','no_partner','conditional','donor_rate']):
                assert math.isclose(s.cell(39+4*i+k,3+j).value,e[metric],abs_tol=1e-12)
    s=cached['S8']
    for i,r in enumerate(measures['S8']['arms']):
        for j,v in enumerate(r[2:]):assert math.isclose(s.cell(36+i,3+j).value,v,abs_tol=1e-12)
    for i,r in enumerate(measures['S8']['contrasts']):
        for j,v in enumerate(r[3:]):assert math.isclose(s.cell(46+i,3+j).value,v,abs_tol=1e-12)
    print('Checked all original cells and styles, all new numerical results, formula caches, ranges and sheet order.')
    print(sha256(out.read_bytes()).hexdigest())
