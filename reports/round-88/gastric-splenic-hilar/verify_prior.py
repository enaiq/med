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
IDS=['10.1001/jamasurg.2022.5307', '10.1001/jamasurg.2024.1023', '10.1097/sla.0000000000001814', '10.12677/acm.2022.124453', '10.12354/j.issn.1000-8179.2024.20240666', '10.3760/cma.j.cn441530-20220322-00111', 'nct02333721', 'nct00112099', 'pmc9857675', 'pmc11238028']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.1001/jamasurg.2024.1023" "78" "6.8" FUGES PubPeer correction', '"10.1001/jamasurg.2024.1023" "55.1" "57.4" survival correction erratum', '"10.1001/jamasurg.2024.1023" PubPeer correction erratum', '"10.12677/acm.2022.124453" "77%" "42%" 勘误', '"10.1097/SLA.0000000000001814" "77" "42" "30.3" Japanese 0.0004', '"FUGES-02" "17.01" "6.5" therapeutic value index'], 'known': [{'url': 'https://doi.org/10.1245/s10434-023-13355-0', 'scope': 'Existing editorial discussion of the scope of No. 10 lymphadenectomy indications.'}, {'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC13832766/', 'scope': 'Published review separately treats FUGES-02 and JCOG0110; it transcribes 5-year DFS as source-reported rather than performing the pixel/baseline checks.'}], 'coverage': 'Searches of public indexed publisher pages, identifiers and target lines; three bounded public catalogue data snapshots. The comparison addresses specific lines, not every prior public discussion.', 'med_dedup': 'Public untruncated repository tree snapshot SHA 13fd4296a6be72a0b52c2b7e0078771efd6d0ed9aa9a648806297883736df0ed, 4129 paths. R14 gastric surgery report covers SWEET/CLASS-01/CLASS-02. Earlier gastric adenocarcinoma, screening and other models kept separate.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
