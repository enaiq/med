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
IDS=['10.19401/j.cnki.1007-3639.2024.12.005','10.1097/cm9.0000000000003014',
     'chictr1800019213','10.1001/jamadermatol.2022.1034','nct02281682','10.1056/nejmoa1811850',
     '10.35541/cjd.20210561','10.35541/cjd.20240405','10.35541/cjd.20220284',
     '10.1002/cncr.24284','10.1111/j.1365-2133.2007.07946.x']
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
   'queries':['"10.19401/j.cnki.1007-3639.2024.12.005" correction erratum 更正 皮肤',
              '"10.1097/CM9.0000000000003014" correction Table 1 93 96 PubPeer',
              '"ChiCTR1800019213" Olsen III 3级 入选更正',
              '"10.1001/jamadermatol.2022.1034" "20.9" "2.4" correction PubPeer'],
   'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'url':'https://pubmed.ncbi.nlm.nih.gov/31529471/','observation':'Prior independent critique of Jansen 2019; confirms the 75% twelve-month trial endpoint and blinding. No priority claimed for those points.'},
    {'doi':'10.1001/jamadermatol.2022.1034','observation':'Original secondary analysis itself identifies the Jansen 624-person trial and separately discloses long-term post-protocol follow-up.'},
    {'doi':'10.1002/cncr.24284','observation':'The source already distinguishes participant count, lesion unit and classification. The audit tracks subsequent published wording.'}
   ],
   'coverage':'Exact catalogue matches and indexed DOI/title queries are bounded. PubPeer links support manual retest. Zero does not establish global priority.',
   'repository_dedup':'Recursive enaiq/med main tree at R73 wake: separates prior cutaneous biopsy/skin lesion image and facial BCC Mohs scopes from AK trial registry, domestic clinical tables, and cSCC risk endpoints.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
