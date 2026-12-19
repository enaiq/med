#!/usr/bin/env python3
"""Exact identifier checks of the three bounded public integrity inventories."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
ids=sorted(x.casefold() for x in [
 '10.1200/JCO.2008.21.3991','10.21147/j.issn.1000-9604.2019.04.01',
 '10.3760/cma.j.issn.0253-2727.2020.07.002','10.3760/cma.j.issn.0253-2727.2023.07.001',
 '10.3760/cma.j.cn121090-20240701-00243','10.1200/JCO.2017.76.8960',
 '10.1056/NEJMoa1614598','10.1097/HS9.0000000000000919','10.1200/JCO.23.00838','NCT01332968'])
inventory={
 'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
 'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv'}
p=argparse.ArgumentParser(); p.add_argument('--cache-dir',type=Path)
a=p.parse_args()
def calc(item):
 file,url=item
 try:
  if a.cache_dir: b=(a.cache_dir/file).read_bytes()
  else:
   with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 publication audit'}),timeout=20) as h:b=h.read()
  s=b.decode('utf-8-sig')
  return file,{'url':url,'snapshot':'2026-12-19 UTC archived public bytes' if a.cache_dir else 'live',
               'sha256':hashlib.sha256(b).hexdigest(),'data_rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),
               'exact_casefolded_substring_counts':{x:s.casefold().count(x) for x in ids}}
 except Exception as e: return file,{'url':url,'status':'unavailable','error':str(e)}
with ThreadPoolExecutor(max_workers=3) as ex:
 cats=dict(ex.map(calc,inventory.items()))
print(json.dumps({'search_date':'2026-12-19 UTC','catalogues':cats,
 'direct_pubpeer_queries':['https://pubpeer.com/search?q='+quote(x,safe='') for x in ids],
 'manual_index_queries':[
 'site:pubpeer.com "10.1200/JCO.2017.76.8960" OR "10.1200/JCO.2008.21.3991" OR "10.1097/HS9.0000000000000919"',
 'PubPeer "10.3760/cma.j.cn121090-20240701-00243" "10.3760/cma.j.issn.0253-2727.2020.07.002" 滤泡 FLIPI2 更正 98 88 77',
 'Hiddemann GALLIUM "4.9 (8.0, 17.7)" correction erratum "76 of 103"',
 '"10.21147/j.issn.1000-9604.2019.04.01" "0 or 1" FLIPI2 "98" malignant lymphoma'],
 'bounded_prior_scope':[
  'Reviewed indexed publisher/correction and external discussion results with the specified articles and printed numerics; the queries surfaced primary sources/earlier text but no separate report of the three specific contrasts as this report defines them.',
  'Earlier third-party-circulated national/NCCN-type guideline text is publication history, not evidence about who introduced a discordance.',
  'Prior Git tree ffc9eaabafe93b898fcaf572bf52782b6261c8b8385ab6407be2bd6960d72251 (4482 paths, complete); read full neighboring primary reports R13 DLBCL-PD-L1 meta-analysis, R60 DLBCL public arrays, R89 MCL ibrutinib Kaplan–Meier precision, and R94 pediatric APL. All concern different diseases, sources and fields.',
  'Public index and DOI tables are not exhaustive. Hit counts alone do not establish novelty.']},ensure_ascii=False,indent=2))
