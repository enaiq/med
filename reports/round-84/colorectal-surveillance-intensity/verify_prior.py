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
IDS=['10.3760/cma.j.issn.1007-5232.2015.02.001', '10.1097/cm9.0000000000003253', '10.3760/cma.j.cn114798-20260224-00139', '10.1007/s10350-007-9030-5', '10.1097/00000658-199402000-00009', '10.1002/cac2.12639', '10.1371/journal.pone.0220533', '10.1001/jama.2018.5623', '10.1001/jamanetworkopen.2024.46243', '10.1001/jama.2013.285718', '10.3310/hta21320', '10.1136/bmjopen-2013-004385', '10.1016/j.gie.2008.05.017', 'pmc6583244', 'pmc11582930', 'pmc6667274', 'nct00225641', 'isrctn41458548', 'isrctn76694943']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"COLOFOL" "Type of cancer" "rounding" correction PubPeer 2018 5623 46243', '"10.1371/journal.pone.0220533" "Wattchow" "correction" OR "comment"', '"10.1371/journal.pone.0220533" "PubPeer" Blacklight metascience surveillance "8039" "7908"', 'site:pubpeer.com "10.1371/journal.pone.0220533" OR "10.1001/jamanetworkopen.2024.46243" OR "10.1097/CM9.0000000000003253"', '"COLOFOL" "FACS" 结直肠癌 术后 随访 死亡 强化 正式刊', '"10.1097/CM9.0000000000003253" PubPeer correction "10.1001/jama.2018.5623" COLOFOL'], 'known': [{'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6726414/', 'scope': 'The 2019 Cochrane review already contrasts the survival evidence and describes trial designs. Generic disagreement about survival benefit is prior.'}, {'url': 'https://pubmed.ncbi.nlm.nih.gov/35031098/', 'scope': 'Popp and colleagues previously explored potential recurrence imbalance in FACS; this is not the current fixed-contrast estimate match.'}, {'url': 'https://clinicaltrials.gov/study/NCT00225641', 'scope': 'Trial identity, frequency groups, and declared outcomes were already public.'}], 'coverage': 'Selected exact IDs, printed discrepancies, corrections, PubPeer visible search index, and three bounded public catalogues. No same-finding match in searched coverage. This is not global priority or absence evidence.', 'med_dedup': 'Root live indexed tree 7cccf201164e807d7367f02601222671e62c2e615fc15acfe1743a4a540613f4, 3974 untruncated paths. Adjacent earlier adult follow-up work includes PDAC/liver surveillance, DYNAMIC adjuvant ctDNA, hematuria and early detection; this audit targets conventional post-curative CRC surveillance and the COLOFOL/FACS publication chain.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
