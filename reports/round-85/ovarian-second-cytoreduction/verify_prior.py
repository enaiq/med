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
IDS=['10.1038/s41591-024-02981-0', '10.1016/s1470-2045(21)00006-1', '10.1200/jco.2024.42.16_suppl.5520', '10.19538/j.fk2023090117', '10.1056/nejmoa2103294', '10.1056/nejmoa1902626', '10.3802/jgo.2022.33.e43', '10.1002/cncr.21845', '10.3760/cma.j.cn112141-20250905-00412', 'nct01611766', 'nct01166737', 'nct00565851', 'pmc8899869', 'pmc6941470', 'pmc11274640']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.1038/s41591-024-02981-0" "correction" "SOC-1" 10/26 residual disease Fig 4 numbers at risk PubPeer', 'site:pubpeer.com "10.1038/s41591-024-02981-0" OR "10.1200/JCO.2024.42.16_suppl.5520" OR "10.3802/jgo.2022.33.e43"', '"SOC-1" "138" "130" "at risk" 2024 surgery 58.1 Figure table comments independent audit', '"5 of 175" "0.6%" "secondary cytoreduction" correction 5520', '"10.19538/j.fk2023090117" "GOG-0213" MSKCC 勘误', '"s41591-024-02981-0" "author correction" "0.6%" "5520" SOC-1 errors PubPeer'], 'known': [{'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC11274640/', 'scope': 'Myhr and colleagues describe contrasting selection rules and clinical effects. Their correct GOG-0213 investigator-judgement wording is a control and the general contrast is prior.'}, {'url': 'https://www.nature.com/articles/s41591-024-02981-0', 'scope': 'The final article directly publishes corrected 2.9%, distinct from 0.6% in the conference abstract. The arithmetic anchoring and actual domestic retransmission were separately checked.'}, {'url': 'https://www.nejm.org/doi/full/10.1056/NEJMoa2103294', 'scope': 'The original source already distinguishes the three trial populations, their registration identity, and surgical selection. These facts are calibration.'}], 'coverage': 'Selected exact IDs, visible web/PubPeer searches by figure and correction keywords, and three catalogue snapshots, not a global novelty or unindexed-coverage claim.', 'med_dedup': 'Untruncated live root  f8224fcc2c588506ed751d494c2c2ee8904ea110d6cbef08e08e9ab72ca3e99a, 4012 paths. Read round-25/nora-recurrent-ovarian-chain and round-52/ovarian-hipec-timing. R25 is PARP after chemotherapy (NCT03705156), R52 is adding HIPEC to surgery and corresponding protocol/citation errors, not SOC-1 vs no surgery. China 2023 .0117 section 5 is expressly excluded.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
