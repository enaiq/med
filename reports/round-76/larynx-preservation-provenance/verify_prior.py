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
IDS=['10.13267/j.cnki.syzlzz.2020.05.008','10.3760/cma.j.cn112137-20241230-02960',
     '10.1056/nejmoa031317','10.1200/jco.2012.43.6097','10.1093/jnci/djv368',
     '10.1056/nejmoa070956','nct00273546','10.1093/annonc/mdn752','10.1056/nejmoa071028',
     'nct00003888','10.1038/sj.bjc.6605860','10.1056/nejm199106133242402',
     '10.3760/j.issn:0253-3766.2005.01.013','10.3760/j.issn:1004-4221.2004.01.001',
     '10.3760/cma.j.issn.1004-4221.2011.05.001','10.18632/oncotarget.15107']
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
   'queries':['"10.13267/j.cnki.syzlzz.2020.05.008" PubPeer 更正 43 45 38 GORTEC 70.3',
              '"10.3760/cma.j.cn112137-20241230-02960" correction 更正 PubPeer 464 74.4 121 120',
              '"10.18632/oncotarget.15107" 240 222 PubPeer correction erratum Yi head neck',
              '"10.1200/JCO.2012.43.6097" corrigendum erratum correction survival 0.61 PubPeer 0.78',
              '"10.1093/jnci/djv368" correction 74.0 58.1 70.3 PubPeer'],
   'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'url':'https://ascopubs.org/doi/full/10.1200/JCO.2017.75.7385','observation':'ASCO guideline explicitly distinguishes active organ preservation, event composites and the overall survival endpoint, and summarizes GORTEC correctly; priority not claimed for this distinction.'},
    {'url':'https://www.astro.org/ASTRO/media/ASTRO/AffiliatePages/arro/PDFs/SupraglotticLarynx.pdf#page=17','observation':'Public US radiotherapy teaching table correctly distinguishes original 5-year LFS and OS; numerical source is original clinical paper.'},
    {'url':'https://wap.cacakp.com/appnews/detail/id/3766','observation':'Previously published Chinese clinical education reuse; a propagated variant, not an independent study.'}
   ],
   'coverage':'Exact catalogue tests, indexed DOI/title/erratum queries and manually recheckable PubPeer URLs. These checks have bounded document and indexing coverage.',
   'repository_dedup':'Live full public enaiq/med main tree at R76 initiation 7bd0df7ccc691dea2e4133f5739842ed90e8d3274f124e8aca725004ea468ff4, 3620 paths untruncated. Compared specific prior head-neck imaging, oral TPF, nasopharynx and recent organ preservation case scopes.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
