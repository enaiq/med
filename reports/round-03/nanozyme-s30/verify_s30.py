#!/usr/bin/env python3
"""Reproduce the published XLSX/XML comparison with Python 3 standard library.

Default: fetch both versioned PMC files and write paired-values.csv/results.json
in the output directory. --source-dir reuses files; --figure-out extracts the
unmodified figure locally for visual verification (it is not republished).
"""
import argparse, csv, hashlib, io, json, statistics, zipfile
from decimal import Decimal as D
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree as ET
BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC12992620.1/'
XLS='41392_2026_2607_MOESM2_ESM.xlsx'; DOC='41392_2026_2607_MOESM1_ESM.docx'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships','w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
BOARD='Supplementary Figure 30b-h'; DOC_MEMBER='word/media/image30.jpeg'
DIGEST={XLS:'648c424e2ab167afe82f5950c01e88ecdb27074883e7fa13eb3a9a2489538765',DOC:'7ce6430fd9f9b544cace1ea1d265e79e2819487273a8ca58f269b5669fa975ab',DOC_MEMBER:'c71ee8925d0b640f2ef77ee21f3d1c4622d2f2fc6a84a183298a4ab28fab5ae3'}
def sha(x): return hashlib.sha256(x).hexdigest()
def xml(z,name):return ET.fromstring(z.read(name))
def rel(z,path):return {e.attrib['Id']:e.attrib['Target'] for e in xml(z,path)}
def get_sheet(z,name):
    sh=next(x for x in xml(z,'xl/workbook.xml').findall('.//s:sheet',NS) if x.get('name')==name)
    name=rel(z,'xl/_rels/workbook.xml.rels')[sh.get('{'+NS['r']+'}id')]
    if name.startswith('/'):name=name[1:]
    else:name='xl/'+name
    ss=[''.join(t.text or '' for t in el.findall('.//s:t',NS)) for el in xml(z,'xl/sharedStrings.xml')]
    cells={}
    for c in xml(z,name).findall('.//s:c',NS):
        val=c.findtext('s:v',None,NS)
        if val is not None:cells[c.get('r')]=ss[int(val)] if c.get('t')=='s' else val
    return cells

def col(l):
    s='';i=l
    while i:i,r=divmod(i-1,26);s=chr(65+r)+s
    return s

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--source-dir',type=Path);ap.add_argument('--out',type=Path,default=Path('.'));ap.add_argument('--figure-out',type=Path);a=ap.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    files={k:(a.source_dir/k).read_bytes() if a.source_dir else urlopen(BASE+k,timeout=120).read() for k in (XLS,DOC)}
    assert all(sha(buf)==DIGEST[k] for k,buf in files.items()), 'Source changed: review the new version before relying on these results.'
    with zipfile.ZipFile(io.BytesIO(files[XLS])) as z:
        c=get_sheet(z,BOARD);positive1=get_sheet(z,'Figure 5b-e,5g-j');positive2=get_sheet(z,'Supplementary Figure 29')
    assert c['D2']=='Tumor volume (mm3)' and c['D12']=='Relative body weight (W/W0)'
    groups=[c[x+'3'] for x in 'DGJM'];assert groups==[c[x+'13'] for x in 'DGJM']; cols=[col(i) for i in range(4,16)]; days=[c['C'+str(i)] for i in range(4,10)];assert days==[c['C'+str(i)] for i in range(14,20)]
    rows=[];base={};means={};means_if_divided_by_baseline={};shifted=0
    for i,t in enumerate(days):
        vals=[];ratios=[]
        for j,x in enumerate(cols):
            ca=x+str(i+4);cb=x+str(i+14); va=c[ca];vb=c[cb];xx=D(va);yy=D(vb);vals.append(xx)
            if i==0:base[x]=xx
            ratios.append(yy/base[x]);shifted+=int(xx==D(c[x+str(14+(i+1)%6)]));rows.append([t,groups[j//3],j%3+1,ca,cb,va,vb,str(xx==yy).lower()])
        def by_group(v):return [round(float(statistics.mean(v[j:j+3])),6) for j in (0,3,6,9)]
        means[t]=by_group(vals);means_if_divided_by_baseline[t]=by_group(ratios)
    canonical='\n'.join(c[x+str(i)] for i in range(4,10) for x in cols).encode();can2='\n'.join(c[x+str(i)] for i in range(14,20) for x in cols).encode()
    pos_cells=[col(k)+str(i) for k in range(4,49) for i in range(3,11)]
    pos=sum(D(positive1[x])==D(positive2[x]) for x in pos_cells)
    with zipfile.ZipFile(io.BytesIO(files[DOC])) as z:
        paras=xml(z,'word/document.xml').findall('.//w:p',NS);cap=next(i for i,v in enumerate(paras) if ''.join(v.itertext()).startswith('Figure. S30. ')); lead=paras[cap-1];rid=lead.find('.//a:blip',NS).get('{'+NS['r']+'}embed');member='word/'+rel(z,'word/_rels/document.xml.rels')[rid];blob=z.read(member);assert member==DOC_MEMBER and sha(blob)==DIGEST[DOC_MEMBER]
        if a.figure_out:a.figure_out.write_bytes(blob)
    results={'paper_doi':'10.1038/s41392-026-02607-6','sources':{k:{'url':BASE+k,'bytes':len(b),'sha256':sha(b)} for k,b in files.items()},'sheet':BOARD,'groups':groups,'days':[int(t) for t in days], 'top':{'heading_cell':'D2','heading':c['D2'],'range':'D4:O9'},'bottom':{'heading_cell':'D12','heading':c['D12'],'range':'D14:O19'},'paired_cells':len(rows),'equal_decimal_values':sum(r[-1]=='true' for r in rows),'identical_xml_numeric_tokens':sum(r[5]==r[6] for r in rows),'top_digest_row_major_raw_xml_tokens_lf_no_final_lf':sha(canonical),'bottom_digest_same_method':sha(can2),'group_means_each_block_by_day':means,'mean_of_within_column_ratios_to_its_first_value_by_day':means_if_divided_by_baseline,'first_row_min_max':[float(min(base.values())),float(max(base.values()))],'last_day_range_all_columns':[float(min(D(c[x+'9']) for x in cols)),float(max(D(c[x+'9']) for x in cols))],'shifted_day_negative_control_data':{'comparisons':72,'equal':shifted,'rule':'compare top day i against bottom day (i+1) modulo 6 within each column'},'same_measurement_positive_control':{'first_sheet':'Figure 5b-e,5g-j','second_sheet':'Supplementary Figure 29','range_both':'D3:AV10','comparisons':len(pos_cells),'equal_decimal_values':pos},'supp_figure':{'docx_member':member,'sha256':sha(blob),'caption_paragraph_zero_based_in_all_docx_paragraphs':cap,'identification':'embedded artwork immediately preceding the S30 legend'}}
    with (a.out/'paired-values.csv').open('w',newline='') as h:
        w=csv.writer(h,lineterminator='\n');w.writerow(['day','source_group','column_within_group','S30b_cell','S30c_cell','S30b_xml_value','S30c_xml_value','equal_decimal']);w.writerows(rows)
    (a.out/'results.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');print(f"{results['equal_decimal_values']}/{len(rows)} equal; control {pos}/{len(pos_cells)}; shifted {shifted}/{len(rows)}.")
if __name__=='__main__':main()
