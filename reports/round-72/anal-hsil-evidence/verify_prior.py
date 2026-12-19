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
IDS=['10.3760/cma.j.cn113855-20251219-00674','10.1056/nejmoa2201048',
     'nct02135419','10.1002/cncr.32581','10.1093/ofid/ofz191',
     '10.1093/ofid/ofad371','10.1002/bjs.4994','10.1111/j.1445-2197.2006.03837.x',
     '10.1097/qai.0000000000001535','10.1097/dcr.0000000000002365',
     '10.1007/s10350-004-6813-9','10.1002/lsm.22062','10.1093/cid/ciy615',
     '10.1002/ijc.34734','10.1002/cncr.31035','10.1002/ijc.34850',
     '10.3760/cma.j.cn112141-20200830-00679']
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
   'queries':['"10.3760/cma.j.cn113855-20251219-00674" 勘误 更正 共识 62 50',
              '"10.1002/cncr.32581" "10.3760/cma.j.cn113855-20251219-00674" PubPeer',
              '"10.1097/DCR.0000000000002365" "17.7" "29" Goldstone',
              '"10.1111/j.1445-2197.2006.03837.x" Watson anal 45 13% 72 follow-up AIN',
              '10.3760/cma.j.cn113855-20251219-00674 更正 复核 Gaisa Goldstone van der Snoek PubPeer'],
   'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'doi':'10.1093/ofid/ofad371','observation':'2023 primary erratum already corrected the original Table 2 sensitivity point and specificity interval; the audited item is its later exact retransmission in the Chinese consensus.'},
    {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC3488563/','observation':'The 2012 review describes the earlier natural-history series under surveillance/treatment.'},
    {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC6479653/','observation':'The 2019 review already used the untreated 9–13% five-year wording; this is prior transmission, not part of an originality claim.'},
    {'doi':'10.1097/DCR.0000000000002365','observation':'The authors themselves disclose reusing ten pilot subjects for longer-term analysis; the new check is the exact source routing of the domestic [70] citation.'}
   ],
   'coverage':'Exact catalogue matches and indexed DOI/title queries are bounded. URLs for manual retest are supplied; zero is not proof of global priority.',
   'repository_dedup':'Checked current enaiq/med recursive main tree for anal/ANCHOR/HSIL and recent CRC and cervical branches; report concerns a distinct biopsy-confirmed anal HSIL endpoint and domestic consensus.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
