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
IDS=['10.1056/nejmoa2408154','10.1056/nejmoa2401726','10.1158/1078-0432.ccr-25-3609','10.3760/cma.j.cn112330-20231207-00173','10.1200/jco.2024.42.4_suppl.lba53','nct03732677','nct03244384','ema/196723/2025','pmc11698643','pmc13127607','jRCT2080224149'.casefold()]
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
m={'search_date':'2026-12-19 UTC','queries':['"NIAGARA" "29.6" "14.2" fact check correction PubPeer "中国恶性肿瘤学科发展报告"','"NIAGARA" "AMBASSADOR" "29.6" "14.2" editorial correction "NIAGARA" 10.1056','"10.1158/1078-0432.CCR-25-3609" nivolumab "risk-benefit profile" correction erratum','"EMA/196723/2025" "37.3%" "HR 1.49" Imfinzi correction','"NCT03732677" "0824" clinicaltrials erratum "0.554"','"NIAGARA" "0.554" "0.824" 95.877 hazard ratio FDA EMA NIAGARA','site:pubpeer.com "NEJMoa2408154" OR "NEJMoa2401726" NIAGARA AMBASSADOR'], 'known':[{'url':'https://www.nejm.org/doi/full/10.1056/NEJMoa2408154','scope':'The original primary publication discloses the 59 omitted pCR samples and 28 additional responses; priority is not claimed on that reanalysis.'},{'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC13127607/','scope':'Primary FDA-authored approval summary independently describes the original pCR not reaching its prespecified alpha and the reanalysis as exploratory.'},{'url':'https://www.sohu.com/a/854783411_121124545','scope':'The 2025-01-31 publicly dated reprint already carries the mixed numerical string; it is evidence of publication history rather than an independent integrity finding or a proven direction of copying.'},{'url':'https://www.astrazenecaclinicaltrials.com/study/D933RC00001/','scope':'The sponsor portal reproduces the same malformed literal as ClinicalTrials.gov; one source field appears in multiple carriers.'}], 'coverage':'Exact DOI/registration identifiers in three bounded public catalogues plus targeted lookups for named discrepancy fields and publisher updates.', 'med_dedup':'Nontruncated Git tree 704e75d035303fb9c8c79dba1b3c570d201173575e9ac91a8af540519c03a8ed (4307 paths). Searched 290 earlier report files. R22 POUT covers postoperative upper tract, R65 NMIBC resection and R78 BC2001 bladder preservation and UROMOL separately.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
