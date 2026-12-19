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
IDS=['10.4253/wjge.v11.i3.239','10.1007/s11605-008-0629-1','10.1371/journal.pone.0302204',
     '10.3760/cma.j.cn115610-20220517-00282','10.3760/cma.j.cn112152-20220517-00348',
     '10.3760/cma.j.issn.1007-5232.2020.02.001','10.1038/ajg.2010.171','10.1001/jama.2014.2511',
     '10.1016/j.gie.2020.03.3756','10.1055/s-0033-1344584','10.1016/s1007-4376(09)60052-6','10.1016/j.gie.2014.01.009']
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
   'queries':['10.4253/wjge.v11.i3.239 Pouw exclusion 1/13 correction PubPeer de Matos eradication figure 2',
              '10.1371/journal.pone.0302204 Ackroyd Bright Sie duplicated correction PubPeer 2024 Barrett endoscopy randomized',
              'Cochrane Bright 2007 late report Ackroyd 2004 Barrett APC',
              '10.3760/cma.j.cn115610-20220517-00282 Barrett RD 0.35 PubPeer erratum; 10.3760/cma.j.issn.1007-5232.2020.02.001 更正'],
   'pubpeer_searches':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7163253/','observation':'Bright 2007 Characteristics of included studies says the report followed patients in Ackroyd 2004. Relationship itself not asserted as new.'},
    {'doi':'10.1055/s-0033-1344584','observation':'Sie lists the two parent RCTs and the three early publications in its original Methods and references.'},
    {'doi':'10.1038/ajg.2010.171','observation':'Expert pathology regrading and its long-term outcomes were distinct groups in the source publication.'}
   ],
   'coverage':'Exact catalogue matching and title/DOI/figure searches are limited to the accessible snapshots and indexed records. Partial PMC JATS for the Cochrane job omits the methods tables; its publisher-formatted HTML evidence is listed separately.',
   'repository_dedup':'Compared with current med main tree and recent rounds: earlier Linxian ESCC trial/dysplasia, upper endoscopic benchmark, and esophageal squamous immune treatment are distinct from Barrett intestinal dysplasia and adenocarcinoma.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
