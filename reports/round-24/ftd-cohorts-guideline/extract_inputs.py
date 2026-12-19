#!/usr/bin/env python3
"""Extract only public aggregate cells from fixed JATS and supplement files."""
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'

def normstr(s): return ' '.join(s.split()).translate(str.maketrans('‐‑−','---'))
def norm(e): return normstr(''.join(e.itertext()))
def table(xml,id_):
    t=xml.find(f'.//table-wrap[@id="{id_}"]')
    return [[norm(c) for c in row if c.tag in ('td','th')] for row in t.findall('./table//tr')]
def docx_tables(path):
    with ZipFile(path) as a: d=ET.fromstring(a.read('word/document.xml'))
    return [[[normstr(''.join(z.text or '' for z in c.iter(W+'t'))) for c in r.findall(W+'tc')]
             for r in t.findall(W+'tr')] for t in d.findall(f'./{W}body/{W}tbl')]
def k(s): return int(re.match(r'^\d+',s).group())
def matching_number(s): return re.findall(r'\d+(?:\.\d+)?',s)

def extract(path):
    x=ET.parse(path/'xi-pmc.xml'); xb=ET.parse(path/'chi261.xml'); xa=ET.parse(path/'atn.xml')
    assert x.findtext('.//article-id[@pub-id-type="doi"]')=='10.1002/alz.14215'
    assert xb.findtext('.//article-id[@pub-id-type="doi"]')=='10.1186/s13195-024-01493-w'
    assert xa.findtext('.//article-id[@pub-id-type="doi"]')=='10.1002/alz.12233'
    xt=table(x,'alz14215-tbl-0001'); tx=table(xb,'Tab1'); ta=table(xa,'T3'); box=docx_tables(path/'xi-s002.docx')
    subxt={k1:[{'median':v[0],'q1':v[1],'q3':v[2]} for v in map(matching_number,row[1:7])] for row in xt
           for k1 in [row[0].split()[0] if row[0] else ''] if k1 in ('MMSE','MoCA','ADL','NPI','Education','Disease')}
    xa_groups=['normal','AD_continuum','mixed_AD_and_SNAP','pure_SNAP']
    mat={}
    for row in [ta[:5],ta[5:]]:
        group='tau' if row[0][0].startswith('A.') else 'nfl'
        mat[group]={'AD':[k(r[1]) for r in row[1:]],'FTLD':[k(r[2]) for r in row[1:]]}
    xtn=[int(re.search(r'N\s*=\s*(\d+)',s).group(1)) for s in xt[0][1:7]]
    x_counts={row[0].split(',')[0]:[k(x1) for x1 in row[1:7]] for row in xt if row[0] in ('Male, N (%)','Family history, N (%)')}
    x_p={row[0].split(',')[0]:matching_number(row[-1])[0] for row in xt if row[0] in ('Male, N (%)','Family history, N (%)','AAO (years), mean (std dev)')}
    ftd=box[0]; doses={'groups':['Control','FTD','bvFTD','SD','PNFA','FTD-ALS','FTD-P'],
                  'n':[int(re.search(r'[Nn]\s*=\s*(\d+)',s).group(1)) for s in ftd[0][1:8]],
                  'age':list(map(matching_number,ftd[2][1:8])),
                  'female':[k(s) for s in ftd[1][1:8]],
                  'p_age':ftd[2][-1], 'p_ptau':next(row[-1] for row in ftd if row[0].startswith('ptau-181'))}
    xi_age=next(list(map(matching_number,r[1:7])) for r in xt if r[0].startswith('AAO ('))
    moments={r[0]:list(map(matching_number,r[1:])) for r in tx if any(i in r[0] for i in ('Age (','AAO','Minimum disease','MMSE','MoCA'))}
    chi_counts={'n':list(map(k,tx[1][1:]))}
    for r in tx:
        if r[0].startswith(('Female','Early-onset','Genetically')):
            chi_counts[r[0]]=[{'k':k(c),'printed_pct':(matching_number(c)+[None])[1]} for c in r[1:]]
    return {'xiangya_2024':{'doi':'10.1002/alz.14215','groups':['All','bvFTD','PNFA','SD','FTD-ALS','FTD-P'],
            'n':xtn,'median_tables':subxt,'counts_T1':x_counts,'age_at_onset_T1':xi_age,'p_T1':x_p,
            'plasma_S1':doses,'wgs_patient_n':224,'wgs_control_n':2010,
            'ROC_figure6_A': {'GFAP':['0.742','0.681','0.802'],'alpha_syn':['0.742','0.682','0.801'],
                              'NfL':['0.707','0.644','0.770'],'p_tau181':['0.680','0.614','0.745'],
                              'combined_with_age':['0.870','0.827','0.913']},
            'ROC_text_section3_5':{'GFAP':['0.742','0.681','0.802'],'alpha_syn':['0.742','0.682','0.801'],
                              'NfL':['0.707','0.644','0.801'],'p_tau181':['0.680','0.614','0.745']}},
        'xuanwu_2024':{'doi':'10.1186/s13195-024-01493-w','groups':tx[0][1:],'moments':moments,'counts':chi_counts},
        'cousins_2021':{'doi':'10.1002/alz.12233','model_labels_order':xa_groups,'table3':mat,
            'print_abstract':{'tau':['0.44','0.97'],'nfl':['0.93','0.94']},
            'print_body_3_2_2':{'tau':['0.44','0.94'],'nfl':['0.93','0.94']}},
        'cn2026':{'doi':'10.3760/cma.j.issn.0254-9026.2026.09.002','plasma_claim_p':1405,'plasma_claim_n':248,
            'atn_claim_p':[1404,1405],'atn_citation':149,'plasma_citation':59,'xuanwu_citation':58}}

if __name__=='__main__':
    print(json.dumps(extract(Path(sys.argv[1]) if len(sys.argv)>1 else Path('..')),ensure_ascii=False,indent=2))
