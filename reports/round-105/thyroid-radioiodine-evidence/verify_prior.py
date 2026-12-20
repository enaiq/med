#!/usr/bin/env python3
"""Exact identifier counts on three public forensic lists and a frozen med tree."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen

P=argparse.ArgumentParser()
P.add_argument('--cache-dir',type=Path)
P.add_argument('--tree-file',type=Path)
P.add_argument('--crossref-file',type=Path)
A=P.parse_args()
KEYS=['10.3389/fonc.2025.1670978','41229489','pmc12602227','estimabl2','nct01837745','nct01398085',
      '10.1016/s2213-8587(24)00276-6','10.1016/s0140-6736(25)00629-4','10.3969/j.issn.1006-5725.2026.06.007']
URLS={
    'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
    'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
    'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'
}
out={}
for f,url in URLS.items():
    if A.cache_dir:
        b=(A.cache_dir/f).read_bytes()
    else:
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 scholarly publication audit'}),timeout=15) as h:b=h.read()
    t=b.decode('utf-8-sig')
    out[f]={'source':url,'rows':len(list(csv.DictReader(io.StringIO(t)))),
            'sha256':hashlib.sha256(b).hexdigest(),'exact_counts':{k:t.casefold().count(k) for k in KEYS}}
repo={'tree_id':'b289e89e6d5c1b9fb5fa4d77f251af298b1f464e99643b9dfc3b92af5603d680',
      'entries':4865,'terms':['estimabl2','01837745','01398085','radioiodine','thyroid-radioiodine-evidence','1670978','00629-4'],
      'nearby_records_read':{
         'reports/round-16/thyroid-active-surveillance/report-zh.md':'Preoperative microcarcinoma active surveillance, no postoperative RAI randomisation',
         'reports/round-17/thyroid-cohort-provenance/README.md':'GEO tissue array / spatial data',
         'reports/round-19/thyroid-spatial/report-zh.md':'CEL IDs and validation tissue overlap',
         'reports/round-32/direction-thyroid-chain/report-zh.md':'Advanced radioiodine-refractory treatment DIRECTION',
         'reports/round-54/thyroid-nodule-predictive-values-audit/report-zh.md':'Thyroid nodule classifiers and Wilson intervals',
         'reports/round-62/thyroid-overdiagnosis/report-zh.md':'Population numbers and incidence, not postoperative trials'
       }}
if A.tree_file:
    tree=json.loads(A.tree_file.read_text());assert tree['sha']==repo['tree_id'] and len(tree['tree'])==repo['entries'] and not tree['truncated']
    repo['exact_path_counts']={k:sum(k in x['path'].casefold() for x in tree['tree']) for k in repo['terms']}
r={'checked_utc':'2026-12-20','catalogues':out,'repository':repo,
   'queries':[
     'site:pubpeer.com "10.3389/fonc.2025.1670978" OR "41229489" OR "PMC12602227"',
     'site:metascienceobservatory.org OR site:blacklight.science "1670978" OR "ESTIMABL2" OR "PMC12602227" thyroid',
     '"10.3389/fonc.2025.1670978" correction corrigendum retraction "98" ultrasound 95 104 thyroid Yang',
     '"1670978" "abnormal scan" "ESTIMABL2" thyroid meta-analysis structural correction retraction'],
   'pubpeer':{'url':'https://pubpeer.com/search?q=10.3389%2Ffonc.2025.1670978',
              'indexed_result':'No exact topical annotation in available search results. The direct public HTML returned HTTP 403 in this environment, so comments outside inspected indexes remain unverified.'},
   'known_prior':[{'doi':'10.3390/endocrines7040075','url':'https://www.mdpi.com/2673-396X/7/4/75',
      'scope':'Prior narrative review Section 5 distinguishes ESTIMABL2 composite event-free proportion from IoN RFS, cites the Yang aggregate, explains interpretation limits.'},
     {'doi':'10.1016/S0140-6736(25)00629-4','url':'https://www.thelancet.com/action/showPdf?pii=S0140673625006294#page=2',
      'scope':'Original article already distinguishes endpoints and recruits; the present reconstruction concerns how a later meta-analysis uses original fields.'},
     {'doi':'10.1016/S2213-8587(24)00306-1','url':'https://researchinformation.umcutrecht.nl/en/publications/one-step-closer-to-the-end-of-postoperative-radioactive-iodine-th/',
      'scope':'Trial-era editorial about possible omission of treatment, distinct from provenance of the later Yang figure.'}]}
if A.crossref_file:
    f=A.crossref_file.read_bytes()
    d=json.loads(f)['message']
    assert d['DOI'].casefold()==KEYS[0]
    r['correction_registry']={'url':'https://api.crossref.org/works/10.3389/fonc.2025.1670978','sha256':hashlib.sha256(f).hexdigest(),
        'update_to':d.get('update-to',[]),'updated_by':d.get('updated-by',[]),
        'relation_types':sorted(d.get('relation',{}))}
print(json.dumps(r,ensure_ascii=False,indent=2))
