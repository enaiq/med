#!/usr/bin/env python3
"""Verify the official original anchors of the R45 PUMCH supplement."""
import argparse
from pathlib import Path
import hashlib
import json
import re
import subprocess
import unicodedata

arg=argparse.ArgumentParser(description=__doc__)
arg.add_argument('raw',type=Path)
d=arg.parse_args().raw

def norm(x):
    x=unicodedata.normalize('NFKC',x.lower())
    return ' '.join(x.replace('·','.').split())

def check(file, page, sha, tokens):
    p=d/file
    s=hashlib.sha256(p.read_bytes()).hexdigest()
    if sha is not None: assert s==sha,(file,s)
    cmd=['pdftotext','-f',str(page),'-l',str(page),'-layout',str(p),'-']
    txt=norm(subprocess.check_output(cmd).decode())
    for t in tokens: assert norm(t) in txt,(file,page,t)
    return {'file':file,'pdf_page':page,'sha256':s,'visible_anchors':tokens}

cn='a155fb13ecbf18624f3820c42c38fb8c40ca10ac51b2afa816f57211d5baf374'
rows=[
 check('pumch-2022.pdf',4,cn,
       ['每天服用 600 mg 阿司匹林','可降低 ls⁃ec 的发病率','萘普生治疗也有助于延长同一患者群体的生存期','[26]']),
 check('pumch-2022.pdf',6,cn,['[26]','Burn J, Sheth H, Elliott F','Lancet, 2020, 395: 1855⁃ 1863']),
 check('burn-2020-PMC.pdf',5,None,['Endometrium–uterine','8 (2%) 17 (4%) 25 (3%)']),
 check('burn-2020-PMC.pdf',6,None,['among women on aspirin compared with 17 on placebo','0.22–1.11; p=0.09']),
 check('burn-2020-app.pdf',20,None,['endometrial cancer intention-to-treat','HR 0.50 (95% CI 0.22-1.11) p=0.09'])
]
f=d/'naproxen-reg.json'
assert f.is_file(), f
if f.is_file():
 t=json.loads(f.read_text())['protocolSection']
 out=t['outcomesModule']['primaryOutcomes']
 assert t['identificationModule']['nctId']=='NCT02052908'
 assert all('survival' not in str(x).lower() for x in out)
 assert any('prostaglandin' in str(x).lower() or 'pge2' in str(x).lower() for x in out)
 rows.append({'file':f.name,'url':'https://clinicaltrials.gov/api/v2/studies/NCT02052908','required_protocol_id':t['identificationModule']['nctId'],
              'primary_outcomes':[{k:x[k] for k in ('measure','timeFrame') if k in x} for x in out]})
print(json.dumps(rows,indent=2,ensure_ascii=False))

