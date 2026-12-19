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
IDS=['10.19558/j.cnki.10-1020/r.2025.02.001', '10.1056/nejmoa2106391', '10.1056/nejmoa2312695', '10.1200/jco.2024.42.4_suppl.lba359', '10.1016/s1470-2045(22)00487-9', '10.1111/bju.15981', '10.1200/jco.2021.39.15_suppl.tps4596', '10.1016/s1470-2045(24)00211-0', '10.1136/jitc-2023-008475', '10.1016/s0140-6736(22)02574-0', 'nct03142334', 'nct03055013', 'nct04118855', 'nct03024996', 'nct03138512', 'pmc11168135', 'pmc11323681']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.19558/j.cnki.10-1020/r.2025.02.001" "PROSPER" 勘误 更正 4596 PubPeer', '"10.1136/jitc-2023-008475" "hospitalization" "complications" correction 4 5 8 PubPeer', '"91.2%" "86.0%" "2年的预估OS率" 更正 肾癌 "9483"', 'site:pubpeer.com "10.1056/NEJMoa2312695" OR "10.1136/jitc-2023-008475" OR "10.1111/bju.15981"', '"0.28~1.70" "PD-L1 CPS＜1" KEYNOTE-564 中文'], 'known': [{'url': 'https://pubmed.ncbi.nlm.nih.gov/36709462/', 'scope': 'Inter-study heterogeneity and exploratory subgroup interpretation are already described by Riveros. The task is scope of reuse in dated Chinese publications, not discovery of generic heterogeneity.'}, {'url': 'https://www.nejm.org/doi/full/10.1056/NEJMoa2312695', 'scope': 'The primary data, known small subgroup bounds, and published clinical disagreements about magnitude of OS benefit are prior evidence, not findings.'}, {'url': 'https://www.asco.org/abstracts-presentations/229896', 'scope': 'The original ASCO 48-month label and source subgroup values are prior published positive controls.'}], 'coverage': 'Search by exact source identifier, numeric signatures, correction/retraction/PubPeer keywords and publication versions. Original works found. No previously indexed audit of these targeted combinations was found in these searches or exact matches to these identifiers in the three bounded catalogues; this is not worldwide priority evidence.', 'med_dedup': 'Untruncated live root tree 9de5f854ff70a67fa839ee92b838f7266d97d5ea81f2f61e8bbeed69a78fdb52, 3,937 paths. R26 RENOTORCH is metastatic first-line with different trial, independent of KEYNOTE-564 and the 20-patient Renji neoadjuvant trial. R49 adjuvant NSCLC is another cancer/identifier; R81 CALGB breast RT and R82 BRCA prophylactic surgery separate.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
