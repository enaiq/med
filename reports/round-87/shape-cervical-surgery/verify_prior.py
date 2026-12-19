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
IDS=['10.1056/nejmoa2308900','nct01658930','10.1200/jco.2023.41.17_suppl.lba5511','10.19401/j.cnki.1007-3639.2024.04.002','10.3802/jgo.2025.36.e72','10.1200/jco.24.00440','10.1016/j.ijgc.2024.100001','pmc11790998','pmc11910188','pmc12626566','38416430','34493587']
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
m={'search_date':'2026-12-19 UTC','queries':['"NEJMoa2308900" "97.5" "97.8" SHAPE registration correction PubPeer','"SHAPE" "2.5%和2.2%" 根治 广泛 子宫颈癌 原版 勘误 指南','"10.3802/jgo.2025.36.e72" "1.01" "correction" "2.52%" pubpeer','"10.1056/NEJMoa2308900" PubPeer correction erratum','"ConCerv" "2.5%" "44" 术 宫颈 复发 "100" 中国 2024 2023 指南','"10.1056/NEJMoa2308900" "1.12" "0.47" "1.01" "0.42"'], 'known':[{'url':'https://pc.ejgo.org/search.php?code=1114JGO&id=10.3802%2Fjgo.2024.35.e48&vmode=FULL&where=aview', 'scope':'Published prior discussion of noninferiority and nonrandomized access-route uncertainties; no first report claim for these limitations.'},{'url':'https://www.international-journal-of-gynecological-cancer.com/article/S1048-891X%2824%2900027-6/pdf#page=7', 'scope':'Authors already disclose route was not randomized; correct scope positive control.'}], 'coverage':'Visible crawled article sources, correction queries, exact identifiers in three bounded public inventory snapshots and archive topic dedup. No claim of global first discovery.', 'med_dedup':'Untruncated med tree 914d8d0de52511bbe15c8781e3879cc50d111ba3807aa0569af937f5dd657740 (4091 entries). R51 PHENIX full report compared pelvic nodal mapping +/- dissection with independent SENTICOL-2; excluded those and other past cervical endpoints. R16 surveillance, R75 rectal preservation, R78 BC2001 already documented and not included.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
