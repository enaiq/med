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
IDS=['10.3760/cma.j.cn441530-20240227-00075','10.3760/cma.j.cn441530-20240227-00074',
     '10.3760/cma.j.issn.1671-0274.2020.01.001','10.1200/jco.22.00032','10.1200/jco.23.01208',
     'nct02008656','10.1001/jamanetworkopen.2023.50903','10.1016/s0140-6736(18)31078-x',
     '10.1001/jamaoncol.2018.5896','10.1186/s13014-021-01746-0','10.1016/j.ejca.2022.07.016',
     '10.1111/codi.15636','10.1097/dcr.0000000000000543','10.1097/sla.0000000000002761',
     '10.1097/sla.0000000000005507','nct02860234','10.1200/jco.2024.42.16_suppl.e15597']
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
   'queries':['"10.3760/cma.j.cn441530-20240227-00075" correction erratum 更正 PubPeer OPRA 28 40',
              '"10.3760/cma.j.cn441530-20240227-00074" correction erratum PubPeer 221 107 318',
              '"10.1200/JCO.22.00032" "10.1200/JCO.23.01208" PubPeer correction 42 33 OPRA',
              '"10.1016/S0140-6736(18)31078-X" "10.1001/jamaoncol.2018.5896" 36 1 PubPeer correction'],
   'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'url':'https://www.fda.gov/media/165281/download#page=36','observation':'US FDA clinical meeting slide already gives OPRA group ordering for the early results, as do the trial publications themselves.'},
    {'url':'https://ascopubs.org/doi/10.1200/JCO.2024.42.16_suppl.e15597','observation':'CWWD 318 and salvage rates already published contemporaneously; same-cohort disclosed controls, not new incidence estimates.'},
    {'url':'https://pubmed.ncbi.nlm.nih.gov/33316218/','observation':'IWWD later conditional survival is from the same registry program, not another independent cohort.'}
   ],
   'coverage':'Indexed correction, DOI/title queries and exact catalogue substrings are bounded. Links support rechecking. No indexed result reproducing the domestic direction-and-attribution observations surfaced in these searches.',
   'repository_dedup':'Live public repository recursive main tree fc53ddff662786dcfd2044af208604d940b937b5ddc12ee543b1a1912f5111f7 at wake, 3569 entries; compared recent case titles and scopes. Distinct from FOWARC, FIND, NICHE, tumor deposits, and colorectal pathology model reports.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
