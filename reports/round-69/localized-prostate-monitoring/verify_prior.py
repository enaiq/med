#!/usr/bin/env python3
"""Compare exact trial/article IDs with three bounded public integrity inventories."""
import argparse
import csv
import hashlib
import io
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
IDS=['10.1056/nejmoa1606220','10.1056/nejmoa2214122','10.1056/nejmoa1113162','10.1056/nejmoa1615869','10.1056/nejmc2406108','10.1245/s10434-023-14838-w','10.4103/iju.iju_271_23','10.19401/j.cnki.1007-3639.2026.09.010','10.3760/cma.j.cn112330-20240110-00019','nct02044172','nct00632983','nct00007644']
CAT=[('blacklight.csv','https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv'),
     ('msosupp.csv','https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'),
     ('msorng.csv','https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv')]
p=argparse.ArgumentParser()
p.add_argument('--cache-dir',type=Path)
a=p.parse_args()
def fetch(q):
 f,u=q
 try:
  if a.cache_dir:b=(a.cache_dir/f).read_bytes()
  else:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 published evidence audit'}),timeout=20) as r:b=r.read()
  s=b.decode('utf-8-sig')
  return f,{'url':u,'snapshot':'2026-12-19 UTC shared same-day publication snapshots' if a.cache_dir else 'live','sha256':hashlib.sha256(b).hexdigest(),'rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),'exact_substring_counts':{i:s.casefold().count(i) for i in IDS}}
 except Exception as e:return f,{'url':u,'status':'unavailable','error':str(e)}
m={'search_date':'2026-12-19 UTC',
   'queries':['ProtecT Hamdy 10.1056/NEJMoa2214122 0.58 0.21 0.61 correction erratum retraction PubPeer',
              '10.1056/NEJMoa2214122 7324 7197 rate person-years swapped correction',
              'Chinese prostate cancer 2022 guideline PIVOT 10 year intermediate risk all-cause',
              '10.1245/s10434-023-14838-w ProtecT table one correction',
              '10.1056/NEJMc2406108 SPCG-4 watchful waiting active surveillance China'],
   'pubpeer_searches':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS[:9]],
   'already_published':[
    {'doi':'10.1016/j.eururo.2021.11.009','observation':'PIVOT 2020 revised 346 to 364 in surgical group, known erratum; not asserted as new.'},
    {'url':'https://uroweb.org/guidelines/prostate-cancer/chapter/treatment','observation':'EAU already explicitly distinguishes ProtecT active monitoring from modern active surveillance.'},
    {'doi':'10.1245/s10434-023-14838-w','observation':'Published secondary table carried the printed ProtecT values; this is evidence of transmission rather than evidence that the source mismatch was publicly identified.'}
   ],
   'coverage':'Exact catalogue matches are limited to each frozen export. Manual wording/identifier searches do not guarantee absence of unindexed comments or publisher updates.',
   'repository_dedup':'Latest med main folder tree reviewed; earlier prostate diagnostic, imaging, high-risk/metastatic treatment, and prostate cell-line papers were checked as separate lines.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
