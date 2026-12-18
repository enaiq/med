#!/usr/bin/env python3
"""Enumerate cases in the changed ranges of the two printed staging tables, not a clinical calculator.
--verify additionally checks source hashes and locates the relevant page fields using pdftotext.
Large files are never stored by the script; --directory reads local originals when supplied.
"""
import argparse, concurrent.futures, hashlib, json, re, subprocess, unicodedata as U
from pathlib import Path
from urllib.request import Request,urlopen

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--verify',action='store_true')
p.add_argument('--directory',type=Path)
a=p.parse_args()
c=json.loads(Path(__file__).with_name('fields.json').read_text())

def read(kv):
    k,m=kv
    if a.directory: b=(a.directory/k).read_bytes()
    else:
        with urlopen(Request(m['url'],headers={'User-Agent':'medical-evidence-review/1.0'}),timeout=35) as f:b=f.read()
    assert len(b)==m['bytes'] and hashlib.sha256(b).hexdigest()==m['sha256'], k
    t=subprocess.run(['pdftotext','-layout','-','-'],input=b,capture_output=True,check=True).stdout.decode().split('\f')
    return k,t
def norm(s):
    s=U.normalize('NFKC',s).casefold()
    for dash in '−–—~～': s=s.replace(dash,'-')
    return ''.join(s.split())
if a.verify:
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as e: sources=dict(e.map(read,c['sources'].items()))
    def expect(name,page,*fields):
        s=norm(sources[name][page-1])
        for f in fields: assert norm(f) in s, (name,page,f)
    expect('nhc-eso.pdf',46,'cT2N0M0 期首选手术治疗','cT2 N1 M0 及 cT3 N0 M0 期推荐新辅助治疗联合手术治疗')
    expect('nhc-eso.pdf',55,'N1 1～2 个区域淋巴结转移','N2 3～6 个区域淋巴结转移')
    expect('nhc-eso.pdf',56,'T1～3 N2 M0')
    expect('nhc-eso.pdf',58,'T1b N0 M0 高/中分化/不确定','IC T1 N0 M0 低分化')
    expect('nhc-eso.pdf',59,'区域淋巴结的数目应该≥15 个','之内但未累及食管胃交界部者，按胃癌分期')
    expect('eso-main-pub.pdf',23,'cT2N0M0: Surgery is the preferred treatment','cT2N0M0 and cT3N0M0: Combination of neoadjuvant')
    expect('eso-app-http.pdf',3,'T1−3 N1 M0','T1b N0 M0 G2−3/GX')
    expect('eso-main-pub.pdf',30,'T1−3 N1 M0','T1b N0 M0 G2−3/GX')
    expect('eso-app-http.pdf',4,'should be more than 15','or with a midpoint in the esophagus side of EGJ','more than 2 cm distal to the EGJ')
    expect('zh-journal.pdf',20,'T1~3N2M0')
    expect('zh-journal.pdf',20,'高/中分化/不确定')
    expect('rice-FACS.pdf',39,'Stage III','cT1-3N2')
    expect('rice-ICCR.pdf',2,'T1b N0 M0 G1-2 IB','T1 N0 M0 G3 IC')
    expect('iccr-site.pdf',2,'cardia cancer without involvement of the OGJ')
    expect('comment.pdf',2,'In terms of lymph node grouping','Concerning neoadjuvant therapy')
def clinical(t,n,ver):
    tags=[]
    if t==1 and n in (0,1): tags+=['I']
    if (t==2 and n in (0,1)) or (t==3 and n==0): tags+=['II']
    if t==3 and n==1: tags+=['III']
    if t in (1,2,3) and n==(2 if ver=='CN' else 1): tags+=['III']
    if n==3: tags+=['IVA']
    return tags
cg=[{'case':f'T{t} N{n} M0','CN':clinical(t,n,'CN'),'EN':clinical(t,n,'EN')}
    for t in (1,2,3) for n in (0,1,2,3)]
def pathological(grade,ver):
    s=[]; k=c['rows']['pAdenocarcinoma']
    if grade in k[f'T1b_IB_{ver}_grades']:s+=['IB']
    if grade==k['T1_IC_shared_grade']:s+=['IC']
    return s
pg=[{'case':f'pT1b N0 M0 {g}','CN':pathological(g,'chinese'),'EN':pathological(g,'english')}
    for g in ('G1','G2','G3','GX')]
def sites(d,j):
    p=0<=d<=2
    # Test stomach-side examples only: the English paragraph states alternative conditions.
    return {'stomach_side_cm':d,'EGJ_involved':j,'CN':['oesophagus' if j and p else 'stomach'],
            'EN_literal':(['oesophagus'] if j or p else [])+(['stomach'] if d>2 else [])}
out={
    'clinical_SCC_M0_T1_to_T3_N0_to_N3':cg,
    'clinical_partition_CN':{'none':sum(not r['CN'] for r in cg),'multiple_distinct':sum(len(set(r['CN']))>1 for r in cg)},
    'clinical_partition_EN':{'none':sum(not r['EN'] for r in cg),'multiple_distinct':sum(len(set(r['EN']))>1 for r in cg),
                             'duplicate_same_stage':sum(len(set(r['EN']))<len(r['EN']) for r in cg)},
    'pathologic_adenocarcinoma_pT1b_N0_M0_grades':pg,
    'stage_II_SCC_management_document_labels':c['rows']['stage_II_SCC_management'],
    'literal_stomach_side_EGJ_examples':[sites(d,j) for d in (1,3) for j in (False,True)],
    'examined_regional_nodes_threshold_examples':[{ 'n':n,'CN':n>=15,'EN':n>15} for n in (14,15,16)],
}
if a.verify:out['primary_PDFs_sha_and_page_checks']='8 sources, 15 page assertions passed'
print(json.dumps(out,ensure_ascii=False,indent=2))
