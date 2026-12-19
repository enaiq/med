#!/usr/bin/env python3
"""Compare exact trial/article IDs with bounded public integrity inventories."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
IDS=[s.casefold() for s in [
 '10.3877/cma.j.issn.2095-3224.2025.03.001','10.13267/j.cnki.syzlzz.2025.031',
 '10.1200/JCO.2003.04.187','10.1245/s10434-008-9966-2','10.1186/s12885-018-4096-0',
 '10.1001/jamasurg.2023.0662','10.1093/bjsopen/zrag002','10.1007/s00384-024-04774-w',
 '10.1200/JCO.22.02644','10.1200/JCO.24.00997','10.1200/JCO-26-00094',
 'NCT02614534','NCT02231086']]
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
 'site:pubpeer.com "10.1093/bjsopen/zrag002" OR "jamasurg.2023.0662" OR "10.1245/s10434-008-9966-2" R 4.2.0 HIPECT4',
 '"HIPECT4" "R, version 4.2.0" randomization release issue or erratum "Arjona" 30 15 184',
 '"10.1093/bjsopen/zrag002" "corrigendum" OR "author correction" "HIPECT4" CONSORT dose 15 mg 30 75',
 '"10.1007/s00384-024-04774-w" "0.0184" correction erratum peritoneal Zhou',
 '"10.1245/s10434-008-9966-2" "45%" "52" figure 3 R-1 correction "medians"',
 '"中华结直肠疾病电子杂志" "结直肠癌腹膜转移" 45% "R1" 勘误 2025 Verwaal 2026'],
 'targeted_indexed_scope':'Queries surfaced the originals, direct published transfers, and prior commentary; no query result provided the compared numeric and version findings as a set. Linked PubPeer searches preserve the query scope, not a complete database export.',
 'known':[
   {'url':'https://ascopubs.org/doi/abs/10.1200/JCO.24.00997','scope':'Already published COLOPEC abstract endpoint correction; the Chinese hospital posting is a source/version transfer example.'},
   {'url':'https://ascopubs.org/doi/10.1200/JCO-26-00094','scope':'Already published correction to COLOPEC 1A risk table; not a finding of this audit.'},
   {'url':'https://jamanetwork.com/journals/jamasurgery/article-abstract/2808481','scope':'Sun and Wei publicly discuss the relationship between clinical primary endpoint, reported HR, and 2/10 recurrence counts; only accessible preview used.'},
   {'url':'https://jamanetwork.com/journals/jamasurgery/article-abstract/2808482','scope':'Horesh and Emile discuss effect and analysis of HIPECT4; accessible preview already distinguishes local and survival endpoints. The separate author reply is DOI 10.1001/jamasurg.2023.3486.'}],
 'coverage':'Exact DOI and registry strings in three public inventories, plus dated targeted index and publisher verification. Includes known corrections as controls; indexing is incomplete.',
 'med_dedup':'Read nontruncated enaiq/med tree f8c0d0f2d9fb036b7f905ab913c02d5f3d0a36f20e64c42ac72a797d9e06a20a (4438 entries) and actual text of reports/round-52/ovarian-hipec-timing/report-zh.md, reports/round-74/crc-tumor-deposits/report-zh.md, reports/round-84/colorectal-surveillance-intensity/report-zh.md. Those reports address ovarian disease, cancer nodules and post-treatment surveillance, respectively; none has these exact trial or downstream findings.'
}
with ThreadPoolExecutor(max_workers=3) as x:
 print(json.dumps({'catalogues':dict(x.map(calc,CAT)),'manual':m},ensure_ascii=False,indent=2))
