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
IDS=['10.3760/cma.j.cn112137-20231113-01082','10.3969/j.issn.1005-8982.2017.18.014',
     '10.7759/cureus.19981','10.1016/j.ejca.2014.08.018','10.1016/s1470-2045(08)70260-2',
     '10.1016/s0140-6736(04)17399-6','10.14924/dermatol.135.1829','10.1136/bjo.2008.141325',
     '10.1111/j.1365-2133.2008.09021.x','10.1159/000300116','10.1111/j.1468-3083.2011.04165.x',
     '10.3760/cma.j.issn.1673-0860.2018.06.010','isrctn65009900']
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
   'queries':['10.3969/j.issn.1005-8982.2017.18.014 238 148 更正 PubPeer Mohs 杨镓宁',
              '10.3760/cma.j.cn112137-20231113-01082 156 256 0.8 更正 质疑 PubPeer 基底',
              '10.7759/cureus.19981 42 36 100 102 correction comment PubPeer Alsaif',
              '10.7759/cureus.19981 recurrence abstract text 0.27 0.44 0.26 0.33 discrepancy',
              '0.0397 Mosterd 日本基底細胞癌 ガイドライン 訂正 1829 2025'],
   'pubpeer_searches':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'url':'https://www.huidziekten.nl/richtlijnen/NVDV-richtlijn-basaalcelcarcinoom-2024.pdf','observation':'Dutch guideline expressly links Smeets, Mosterd and van Loo as three reports from one trial, with the five-year primary P=.397.'},
    {'doi':'10.1016/j.ejca.2014.08.018','observation':'The original investigators explicitly give the zero- and 120-month risk sets; the new document links them to numerators, denominators and two pooled-result renderings in the 2021 review.'},
    {'doi':'10.1136/bjo.2008.141325','observation':'Morris explicitly distinguishes baseline patients, baseline lesions and available follow-up denominators; the new check concerns the later Chinese guideline wording.'}
   ],
   'coverage':'The catalogue exports and their exact searches do not cover every prior report or correction. The report distinguishes prior cohort linkage from this audit of actual analysis inputs.',
   'repository_dedup':'Checked current enaiq/med recursive main tree, including round 69/70 and cancer surgical branches: this Mohs basal-cell chain is separate from the sentinel melanoma, WSI melanocytic skin disease, and other cutaneous bench audits.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
