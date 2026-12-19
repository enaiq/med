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
IDS=['10.1200/jco.22.00471','nct00916708','10.1200/jco.2021.39.15_suppl.5506','10.1200/jco.22.01551','10.1016/j.ygyno.2024.01.050','10.1016/j.ygyno.2025.11.014','10.3802/jgo.2022.33.e43','10.3802/jgo.2023.34.e51','pmc10024150','35858170','38309033','41308226','10.31083/ceog25514']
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
m={'search_date':'2026-12-19 UTC','queries':['"10.1200/JCO.22.00471" PubPeer correction erratum TOTEM','"1,871" "1,884" "TOTEM" "Zola" "excluded" randomized','"TOTEM" "1871" "1847" "1884" surveillance corrigendum','"NCT00916708" "单纯体格检查" TOTEM 子宫内膜癌 随访 勘误','"10.1016/j.ygyno.2024.01.050" "1884" randomized correction','"10.1016/j.ygyno.2025.11.014" 1847 randomized correction','"10.3802/jgo.2022.33.e43" "9.7%" TOTEM correction','"CEOG25514" correction erratum PubPeer distant nine tumor'], 'known':[{'url':'https://ascopubs.org/doi/abs/10.1200/JCO.22.01551?role=tab', 'scope':'Same-issue editorial already highlights shared scheduled imaging in both high-risk arms in the first two years; not claimed as a new finding.'},{'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10024150/', 'scope':'Uses trial minimalist regimen as comparator; criticism of generic intensive testing is pre-existing.'},{'url':'https://www.sciencedirect.com/science/article/abs/pii/S0090825825010984','scope':'SGO Table 1 preserves both early high-risk CT schedules. Its narrative denominators are audited separately.'}], 'coverage':'Public searched queries, exact DOI/identifier counts in three bounded catalogs, recent med source documents checked by topic and ID; publication differences are not universal first-discovery claims.', 'med_dedup':'Untruncated live med tree 57deddf6ffe239de3d187c62f31691d3f8dcb5a3c097ffb4e8b6f47274a412de (4050 paths). Checked R24 DUO-E treatment, R27 staging/tissue, R55 arrays, R81 MRI, R84 COLOFOL rectal/colonic surveillance and R85 ovarian salvage. Existing R85 mention of 10.3802/jgo.2022.33.e43 concerns an ovarian study ID, not its uterine/TOTEM examination unit.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
