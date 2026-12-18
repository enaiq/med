#!/usr/bin/env python3
"""Read public Chen et al. supplementary Table S2 and re-run a leave-row-out sensitivity analysis."""
import argparse, io, json, re, zipfile, math, hashlib
import xml.etree.ElementTree as ET
from urllib.request import Request,urlopen
from pathlib import Path
SLUG='https://ars.els-cdn.com/content/image/1-s2.0-S0009926024006755-'
URL=SLUG+'mmc2.docx'
HASH='9e4f223ed9da2e09eb5d638c68b4aa3116addea787cae5ffc084616373a03e41'
FERN=SLUG+'gr2_lrg.jpg'
FERN_HASH='df21dd1621f9d18c8f26c8b563553da9437afa4d60f0b9644dc6bac2bb1f40d6'
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--data',type=Path,help='Read local publisher DOCX instead of fetching it')
p.add_argument('--verify-figure',action='store_true',help='Also retrieve and hash published Figure 2 JPEG')
p.add_argument('--figure',type=Path,help='Check local publisher Figure 2 JPEG')
a=p.parse_args()
def load(u):
    with urlopen(Request(u,headers={'User-Agent':'medical-literature-evidence-check/1.0'}),timeout=30) as r:return r.read()
b=a.data.read_bytes() if a.data else load(URL)
assert hashlib.sha256(b).hexdigest()==HASH
visual={'url':FERN,'sha256':FERN_HASH,'dimensions_px':[2421,1745],
        'observed_labels':['Liu-2023']+[f'Kim-2018-{n}' for n in range(1,7)]}
if a.verify_figure or a.figure:
    image=a.figure.read_bytes() if a.figure else load(FERN)
    assert hashlib.sha256(image).hexdigest()==FERN_HASH
    visual['sha_verified_this_run']=True
with zipfile.ZipFile(io.BytesIO(b)) as z:a0=ET.fromstring(z.read('word/document.xml'))
ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
def cells(x):return [''.join(t.text or '' for t in c.findall('.//w:t',ns)) for c in x.findall('w:tc',ns)]
def get(index):return [cells(tr) for tr in a0.findall('.//w:tbl',ns)[index].findall('w:tr',ns)]
cohorts=get(0)
tags={row[1]:row for row in cohorts[1:]}
assert tags['Liu-2023'][3]=='479'
assert tags['Kim-2018'][7]=='427'
out=[]
current=None
for i,row in enumerate(get(1)[1:],1):
    if row[0]:current=int(row[0])
    effect,low,high=map(float,re.findall(r'(?<!\d)\d+\.\d+',row[2]))
    assert low<effect<high and 0<low<=1 and 0<high<=1
    out.append(dict(forest_order=i,study_id=current,label=row[1],AUC=effect,lower=low,upper=high,
                    SE_from_printed_CI=(high-low)/3.92,model_type=row[-1]))
assert len(out)==86 and len({r['study_id'] for r in out})==52
kim={r['label']:r for r in out if r['label'].startswith('Kim-2018-')}
liu=next(r for r in out if r['label']=='Liu-2023')
assert len(kim)==6 and all(r['study_id']==23 for r in kim.values())
assert [kim[f'Kim-2018-{i}']['AUC'] for i in range(1,4)]==[.775,.787,.859]
assert all('proposed model' in kim[f'Kim-2018-{i}']['model_type'] for i in (3,6))
def dl(rows):
    terms=[(r['AUC'],r['SE_from_printed_CI']**2) for r in rows]
    weights=[1/v for _,v in terms]; wsum=sum(weights)
    fixed=sum(y/var for y,var in terms)/wsum
    q=sum((y-fixed)**2/v for y,v in terms)
    df=len(terms)-1
    tau=max(0,(q-df)/(wsum-sum(w**2 for w in weights)/wsum))
    wsum_r=sum(1/(v+tau) for _,v in terms)
    random=sum(y/(v+tau) for y,v in terms)/wsum_r
    se=1/math.sqrt(wsum_r)
    return dict(k=len(terms),AUC=random,LCI=random-1.96*se,UCI=random+1.96*se,I2=max(0,(q-df)/q),tau_squared=tau)
scenarios={
    'full_table':[],
    'without_Liu_2023':['Liu-2023'],
    'without_Kim_two_own_model_rows':['Kim-2018-3','Kim-2018-6'],
    'without_Kim_endpoint_all_six_rows':list(kim),
    'without_Kim_endpoint_and_Liu':list(kim)+['Liu-2023']}
checks={k:dl([r for r in out if r['label'] not in drop]) for k,drop in scenarios.items()}
for v in checks.values():v['change_from_full']=v['AUC']-checks['full_table']['AUC']
print(json.dumps({'source':{'url':URL,'sha256':HASH,'bytes':len(b)},'figure2':visual,
   'target_study_rows':{**kim,'Liu-2023':liu},
   'article_reported_full_AUC_CI':[.796,.771,.820],
   'sensitivity_scale':'AUC as reported, not logit; DerSimonian–Laird, SE = 95% CI width / 3.92; all rows are treated as independent for this perturbation only, not an endorsed pooling model.',
   'analysis':checks},indent=2,ensure_ascii=False))
