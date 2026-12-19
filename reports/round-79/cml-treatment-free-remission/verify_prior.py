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
IDS=['10.3760/cma.j.issn.0253-2727.2018.12.005', '10.3760/cma.j.issn.0253-2727.2020.05.001', '10.3760/cma.j.issn.0253-2727.2022.08.004', '10.3760/cma.j.cn121090-20250923-00437', '10.13201/j.issn.1004-2806.2026.01.001', '10.1007/s00432-018-2604-x', '10.1016/s1470-2045(18)30192-x', '10.1182/blood-2016-09-742205', '10.1200/jco.23.01647', '10.3324/haematol.2022.280811', '10.1038/s41375-021-01173-w', '10.1038/s41375-024-02145-6', '10.1038/s41375-024-02184-z', '10.1038/leu.2016.5', 'nct01596114', 'nct03573596', 'nct01784068', 'pmc7348222', 'pmc9593009']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.3760/cma.j.issn.0253-2727.2018.12.005" 朱晓健 Sokal 40 32 勘误 PubPeer', '"10.3760/cma.j.issn.0253-2727.2022.08.004" 118 274 停药 随访 勘误 PubPeer', '"10.3760/cma.j.issn.0253-2727.2020.05.001" "99.8" 停药 98.9 勘误', '"10.13201/j.issn.1004-2806.2026.01.001" DAstop AFTER-SKI after 24 months 14% 勘误', '"10.1200/JCO.23.01647" correction 434 728 713 PubPeer', 'site:pubpeer.com "10.3760/cma.j.issn.0253-2727.2018.12.005" OR "10.3760/cma.j.issn.0253-2727.2022.08.004"'], 'already_published': [{'url': 'https://doi.org/10.1038/s41375-024-02184-z', 'scope': 'Old and corrected DAstop2 figure legends. Domestic adoption of the corrected estimates is a positive control.'}, {'url': 'https://www.sciencedirect.com/science/article/pii/S0006497121026240', 'scope': 'Earlier author abstract discloses the distinction between 728 eligible and the denominators actually observed at six months. Used as denominator validation, not as a new finding.'}, {'url': 'https://pubmed.ncbi.nlm.nih.gov/30612400/', 'scope': 'Indexed Chinese clinical article, separate DOI/links from conference abstract.'}, {'url': 'https://ashpublications.org/blood/article/132/Supplement%201/5443/265627/Retrospective-Analysis-of-Chinese-Chronic-Myeloid', 'scope': 'Preexisting conference results from the same 109-person intake; not an independent cohort.'}, {'url': 'https://github.com/enaiq/med/blob/main/reports/round-50/cml-lineage/report-zh.md', 'scope': 'R50 public expression platforms GSE4170/GSE5550; not CML treatment withdrawal.'}], 'coverage': 'Three dated public exact-string catalogues plus DOI, number, title and erratum web searches. Indexed targeted searches returned no item about the specific newly audited domestic fields above. PubPeer search endpoints are checkable and index coverage varies. Catalogues are not comprehensive.', 'repository_dedup': 'Untruncated live enaiq/med main c24f3e22dd8826e03f7c348ebb685b81bd853de18da46dada7f7bd22d8b84422, 3,763 paths. Read the R50 CML evidence report to verify independent patient source, specific DOIs and outcomes.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
