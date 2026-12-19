#!/usr/bin/env python3
"""Compare exact trial/article IDs with bounded public integrity inventories."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
IDS=[s.casefold() for s in [
 '10.3760/cma.j.cn121090-20241206-00541','10.3760/cma.j.cn121090-20250307-00119',
 '10.1371/journal.pone.0158760','10.1038/s41408-023-00949-w','10.1038/s41408-022-00753-y',
 '10.1186/s13063-018-2812-3','NCT02200978','ChiCTR-IPR-15006821']]
CAT=[('blacklight.csv','https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv'),
 ('msosupp.csv','https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'),
 ('msorng.csv','https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv')]
p=argparse.ArgumentParser();p.add_argument('--cache-dir',type=Path);a=p.parse_args()
def calc(item):
 f,u=item
 try:
  if a.cache_dir: b=(a.cache_dir/f).read_bytes()
  else:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 published evidence audit'}),timeout=20) as r:b=r.read()
  s=b.decode('utf-8-sig')
  return f,{'url':u,'snapshot':'2026-12-19 UTC archived publication snapshots' if a.cache_dir else 'live',
            'sha256':hashlib.sha256(b).hexdigest(),'data_rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),
            'exact_casefolded_substring_counts':{obj:s.casefold().count(obj) for obj in IDS}}
 except Exception as x: return f,{'url':u,'status':'unavailable','error':str(x)}
m={
 'search_date':'2026-12-19 UTC','pubpeer_exact_links':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
 'targeted_indexed_queries':[
 'site:pubpeer.com "s41408-022-00753-y" OR "s41408-023-00949-w" OR "pone.0158760"',
 'SCCLG NCT02200978 "0.038" erratum correction Huang 176 pediatric leukemia',
 '"10.3760/cma.j.cn121090-20241206-00541" P 0.0009 0.009 勘误 96％',
 '"10.1038/s41408-022-00753-y" "3.8–6.8" correction APL15 erratum OR "10.1371/journal.pone.0158760" correction EFS'],
 'targeted_indexed_scope':'The dated targeted index returned original materials; no result in that query set addressed the enumerated comparison fields. Linked PubPeer searches preserve the search inputs, not a complete PubPeer export.',
 'known':[
   {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC8478377/','scope':'Previously published SCCLG interim cohort; its cohort status is expressly disclosed by the authors, not a new concern here.'},
   {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC6126003/','scope':'Preexisting APL15 protocol used for the exact original endpoint definition; not presented as a newly found protocol.'}],
 'coverage':'Exact DOI and registry strings in three public inventories, plus date-bounded targeted indexed PubPeer and publisher searches; indexing is incomplete.',
 'med_dedup':'Read nontruncated enaiq/med tree e5b6138f0bb74933d24bdf247cc6c080f737bec343a09a1b05f7c56d4cb4d8f4 (4394 entries) and actual reports/round-40/apl16-ni-apl2012-provenance/README.md. That report addresses APL16, APL2012, and reference 42; this audit addresses APL15, Ma figure 3 and SCCLG trial, and references 37/40.'
}
with ThreadPoolExecutor(max_workers=3) as x:
 print(json.dumps({'catalogues':dict(x.map(calc,CAT)),'manual':m},ensure_ascii=False,indent=2))
