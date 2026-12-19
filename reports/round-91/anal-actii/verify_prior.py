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
IDS=['10.3877/cma.j.issn.2095-3224.2022.01.002','10.3877/cma.j.issn.2095-3224.2024.06.001','10.1016/s1470-2045(17)30071-2','10.1016/s1470-2045(13)70086-x','10.1038/sj.bjc.6605605','10.1200/jco.2012.43.8085','10.1001/jama.299.16.1914','isrctn26715889','pmc5337624','pmc2853094','pmc3515768']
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
m={'search_date':'2026-12-19 UTC','queries':['site:pubpeer.com "Timing of assessment" Glynne "30071-2" anal','"Glynne-Jones" "556" "78–88" "error" "ACT II" "26 weeks"','"ACT II" "25 fractions" "28 fractions" "assessment" Glynne-Jones "correction"','"10.3877/cma.j.issn.2095-3224.2024.06.001" "26周" "勘误"','"ACT II" "0.063" "0.63" PDQ correction anal','"NCI" "9.58" "0.84" anal PDQ "correction"','"ACT II" "Table 1B" "NX" "nodal status" "correction"'],'known':[{'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7083243/','scope':'2017 Open Access copyright notice correction, body verified.'},{'url':'https://pubmed.ncbi.nlm.nih.gov/33152308/','scope':'2020 further linked correction, content not independently obtained; original-archive findings deliberately version-bounded.'}], 'coverage':'Exact DOI/registration IDs in three restricted public catalogues and targeted correction/PubPeer/site queries. Plain reappearance of a source graphic is not a prior identification of the discrepancy, whereas an inaccessible linked erratum leaves priority unresolved for the affected original article.', 'med_dedup':'Nontruncated Git main tree 610065ce557eceb1aff2e06976baca6affd7d2e38b7c086446721d95c536e19d, 4259 paths; 286 earlier reports searched for ACT II / relevant DOI/ISRCTN. R72 ANCHOR/HSIL prevention excluded.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
