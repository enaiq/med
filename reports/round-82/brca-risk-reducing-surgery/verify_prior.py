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
IDS=['10.1001/jamaoncol.2023.6937', '10.19401/j.cnki.1007-3639.2025.07.010', '10.1001/jamaoncol.2020.7995', '10.1158/1538-7445.sabcs23-gs02-04', '10.1200/jco.2013.53.2820', '10.1001/jama.2010.1237', 'pmc10905374', 'pmc7907985', 'pmc2948529', 'pmc4026578', 'prepare-2025cn1085']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.1001/jamaoncol.2023.6937" "2104/92" 2014 "correction" PubPeer', '"10.1001/jamaoncol.2023.6937" "1182" "1882" oophorectomy correction misprint PubPeer', '"10.19401/j.cnki.1007-3639.2025.07.010" "仅行PBSO" 更正 PubPeer', 'site:pubpeer.com "10.1001/jamaoncol.2023.6937" OR "10.1001/jama.2010.1237" OR "10.1001/jamaoncol.2020.7995" OR "10.19401/j.cnki.1007-3639.2025.07.010"'], 'prior_context': [{'url': 'https://doi.org/10.1093/jnci/djv218', 'scope': 'Prior discussion of immortal person-time when defining surgery groups. The published Kotsopoulos 2024 primary model already handles time-varying surgery, so generic bias discussion is not claimed as new.'}, {'url': 'https://doi.org/10.21037/tcr-2026-1-0067', 'scope': 'Published commentary on Blondeaux 2025 in a different population (young women with established breast cancer). Not included in numerical discrepancies for Kotsopoulos 2024.'}, {'url': 'https://doi.org/10.1001/jamaoncol.2020.7995', 'scope': 'Prior source for the postoperative five-year separation; the HRs themselves are not an original discovery.'}], 'coverage': 'Search matched the source publications and records but returned no focused numerics correction/comment for the specific audit targets. Limited public indexed searches and three bounded published inventories, not an assertion of worldwide priority.', 'med_dedup': 'Live complete main tree 8194ee673c6affd9ca288f1ba03a2df9d553a57e78e1bfe7aa2f823e15438d6b (3892 paths); R18 ovarian screening, R45 Lynch aspirin, R63 breast pharmacologic prevention, and the R81 completed CALGB radiotherapy report cover distinct indications and source IDs.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
