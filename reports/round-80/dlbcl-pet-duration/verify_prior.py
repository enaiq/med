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
IDS=['10.1002/cac2.12462', '10.3760/cma.j.cn112152-20250605-00260', '10.3760/cma.j.cn321828-20240924-00333', '10.1016/s0140-6736(19)33008-9', '10.1016/s1470-2045(06)70664-7', '10.1016/s1470-2045(11)70235-2', '10.1200/jco.20.00999', '10.1200/jco.20.02475', '10.1016/j.annonc.2025.11.006', '10.1182/blood-2017-07-793984', '10.1186/s12885-024-11876-9', 'nct02752815', 'nct00278421', 'nct00400907', 'nct01359592', 'nct01285765', 'pmc10397561']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.1002/cac2.12462" S1 PFS24 11 15 erratum correction PubPeer', '"10.1002/cac2.12462" "80.2" "63.9" MInT label correction', '"NCT02752815" four cycles two rituximab phase 4 3 registration statement', '"10.3760/cma.j.cn112152-20250605-00260" FLYER 4 6 phase trial applicability', 'site:pubpeer.com "10.1002/cac2.12462" OR "10.1016/S0140-6736(19)33008-9" OR "10.1016/S1470-2045(11)70235-2"', '"10.1200/JCO.20.02475" S1001 erratum corrected'], 'already_published': [{'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7840094/', 'scope': 'Known S1001 correction; specifies patient characteristics. This is not counted as new.'}, {'url': 'https://doi.org/10.1016/S1470-2045(11)70235-2', 'scope': 'Original MInT mature trial update, repository links author curves preserved in teaching. Its correctly labeled PFS/OS are not claimed as novel; the identical Chinese duplicate in two columns is the case.'}, {'url': 'https://doi.org/10.1186/s12885-024-11876-9', 'scope': 'Separate original clinical report reproduces correct MInT R-CHOP OS versus PFS labels.'}], 'coverage': 'Exact bounded public catalogue queries and indexed DOI, endpoint, number, title and correction search. No matched targeted record other than the listed known erratum and published source papers. PubPeer direct query links are retained; search coverage is not proof of absence.', 'repository_dedup': 'Untruncated live med main c87dd792e05d274df735d95484a661b4769261d9c0a6f4f180de3707e88fec0b, 3804 paths; R13 PD-L1 meta, R31 POLARIX and R60 expression validation have different DOI, endpoints and trial populations.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
