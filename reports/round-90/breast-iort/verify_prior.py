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
IDS=['10.1002/cac2.12258', '10.12354/j.issn.1000-8179.2025.20250595', '10.1136/bmj.m2836', '10.1001/jamaoncol.2020.0249', '10.1016/s0140-6736(13)61950-9', '10.1016/s1470-2045(21)00080-2', 'nct00983684', 'nct01849133', 'pmc8923130', 'pmc7500441', 'pmc7348682']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.1002/cac2.12258" correction OR erratum PubPeer "100.0%" DFS ASTRO 451', '"Long-term outcomes" "cac2.12258" "4 distant" correction PubPeer "451"', '"m2836" "60" "24" local recurrence TARGIT Table 3 rapid response Vaidya cumulative recurrence 2020 bias', '"TARGIT-A" "23/3375" "11/3375" CSCO 勘误 更正'], 'known': [{'url': 'https://www.bmj.com/content/370/bmj.m2836/rapid-responses', 'scope': 'Prior international debate, including authors’ reply on timing-stratum combined analyses, not a new claim.'}, {'url': 'https://www.bmj.com/content/370/bmj.m2836/rr-14', 'scope': 'Existing trial steering and combined-analysis criticism, separated from named Chinese source fields.'}], 'coverage': 'Exact DOI/registration IDs against three bounded public snapshots and targeted correction/PubPeer/web searches. Distinguishes public critiques of trial design from new verified supplement, chart and citation fields.', 'med_dedup': 'Nontruncated Git main tree 5982db117703e2b6f4e05a45a406586170518c0465ceb009ac817278b888a724 (4214 paths); 282 prior local reports exact checked. R81 radiation omission evidence is a different intervention from intraoperative partial irradiation.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
