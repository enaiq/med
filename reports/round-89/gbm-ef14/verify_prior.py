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
IDS=['10.1186/s41016-022-00294-0', '10.3760/cma.j.cn112050-20210406-00165', '10.1001/jama.2017.18718', '10.1002/cam4.210', '10.1038/bjc.2015.238', '10.1053/j.seminoncol.2014.09.008', '10.1053/j.seminoncol.2014.09.010', 'nct00916409', 'nct00379470', 'pmc9440597', 'pmc5820703']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.1186/s41016-022-00294-0" "12.63" correction OR erratum OR PubPeer', '"10.1186/s41016-022-00294-0" "Kanner" "Mrugala" swapped swapped report', '"10.1001/jama.2017.18718" "0.22-0.77" correction "94" table 3 EF14'], 'known': [{'url': 'https://pubmed.ncbi.nlm.nih.gov/29562063/', 'scope': 'JAMA 2018 original correction; final article says signature block and Table 2. Current checks are Table 3, Figure 1 and current Figure 4 caption.'}, {'url': 'https://www.nature.com/articles/bjc2015404', 'scope': 'British Journal of Cancer 2015 corrigendum clearly published. Referenced dose groups and survivals taken from the corrected article.'}, {'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9040518/', 'scope': 'Later dedicated elderly EF-14 subgroup published Table 2 correction; this is not the JAMA figure-caption audit.'}, {'url': 'https://www.hca.wa.gov/assets/program/tumor-treating-fields-final-report-20181016.pdf#page=132', 'scope': 'Prior HTA already identifies Wong and Kanner as EF-11 subgroups; the new check is their new handling and mislabels in Li 2022.'}, {'url': 'https://link.springer.com/content/pdf/10.1007/s11060-023-04348-w.pdf#page=6', 'scope': '2023 independent forest correctly attributes HR 0.43 [0.29,0.63] to Mrugala, positive control; not an allegation about the previous forest.'}], 'coverage': 'Exact DOI/registration keys in three public snapshots and targeted corrections, comments and chart-number queries. Limits any claim of originality to the audited row identity, recovered model and tracked downstream replication.', 'med_dedup': 'Public nontruncated tree at 3b25b619a092dac432ce027970e96db9ab3c54da7637fba5fe7e8c98978d9ae5 (4171 paths). Prior R18 brain cell types, R52 GlioML and R68 BraTS are separate computational cases, no shared EF-14, EF-11 or Li targets.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
