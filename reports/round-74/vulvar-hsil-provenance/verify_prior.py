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
IDS=['10.19538/j.fk2022120112','10.13390/j.issn.1672-1861.2020.04.034',
     '10.1016/s1470-2045(14)70456-5','10.1111/1471-0528.15124','isrctn34420460',
     '10.1016/j.ygyno.2013.06.006','10.1097/01.aog.0000258783.49564.5c',
     '10.1097/igc.0b013e3182a57fd6','10.1016/j.gyobfe.2006.12.010',
     '10.1016/j.ejca.2013.06.033','10.1016/j.ygyno.2005.02.012','10.1002/ijc.33198',
     '10.1097/01.aog.0000187301.76283.7f','10.3390/cancers13246170',
     '10.1016/s0140-6736(22)00469-x','nct01861535']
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
   'queries':['"10.19538/j.fk2022120112" "10.13390/j.issn.1672-1861.2020.04.034" 外阴 共识 更正 / exact DOI and title separately',
              '"10.1016/S1470-2045(14)70456-5" "10.1111/1471-0528.15124" RT3VIN 87 78 PubPeer erratum',
              'van Seters 3322 108 vulvar neoplasia and de Sanjose 509 587 correction / PubPeer',
              '中国 外阴癌前病变 共识 西多福韦 87 78 48.3 氩束 引文 2022'],
   'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
   'already_published':[
    {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC9279839/','observation':'Professional societies provide original conditions and separate citations for early and late RT3VIN; independently distinguish uncombined laser and laser+excision.'},
    {'url':'https://pubmed.ncbi.nlm.nih.gov/16472846/','observation':'Published correspondence on the natural-history review; citation is indexed, content not assessed. Scope of audit is domestic publication transmission.'},
    {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC5518939/','observation':'International intermediary cited by 2020 consensus, existing 39-country evidence and genotype description; primary counts distinguish its analysis units.'}
   ],
   'coverage':'Exact catalogue matches and indexed DOI/title searches are bounded. No mapped domestic correction surfaced in indexed queries. PubPeer link set supports manual retest; site index and content coverage are not equivalent.',
   'repository_dedup':'Recursive enaiq/med main tree read at R74 wake, no vulvar/VIN/RT3VIN/PITVIN report path; recent anal, cervical, skin and primary breast cases have distinct trial IDs and publication anchors.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
