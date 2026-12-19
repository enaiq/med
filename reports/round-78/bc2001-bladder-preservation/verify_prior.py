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
IDS=['10.3760/cma.j.cn112152-20220113-00035', '10.3760/cma.j.cn112152-20240602-00231', '10.3760/cma.j.cn112152-20220714-00490', '10.1016/j.ajur.2015.04.016', '10.1016/j.eururo.2012.11.015', '10.1016/j.urolonc.2017.10.002', '10.1016/j.critrevonc.2015.04.006', '10.1016/j.clgc.2021.03.007', '10.1016/s1470-2045(23)00170-5', '10.1056/nejmoa1106106', '10.1016/j.eururo.2022.04.017', '10.1016/j.ijrobp.2013.06.2044', '10.1016/j.eururo.2019.11.001', '10.1016/s1470-2045(20)30607-0', 'isrctn68324339', 'nct00024349', 'nct00033436', 'pmc4074352', 'pmc5730754']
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
  'queries':['"10.1016/j.ajur.2015.04.016" "59.7%" "64.1%" erratum correction citation quality PubPeer 777', '"10.1016/j.urolonc.2017.10.002" "30,293" "27,867" correction 976 PubPeer meta denominator Fahmy', '"10.3760/cma.j.cn112152-20240602-00231" "BC2001" 勘误 更正 "10.3760/cma.j.cn112152-20220113-00035"', '"10.3760/cma.j.cn112152-20220714-00490" "32.638" "32.238" 勘误 更正 PubPeer', '"10.1016/j.eururo.2022.04.017" 218 219 error correction erratum PubPeer', 'site:pubpeer.com "10.3760/cma.j.cn112152-20220113-00035" OR "10.3760/cma.j.cn112152-20240602-00231" OR "10.1016/j.eururo.2022.04.017"'],
  'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
  'already_published':[{'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4074352/', 'observation': 'Huddart 2013 original correction added missing numbers with data beneath Figure 3. The volume sample discrepancy audited here is Hall 2022 abstract versus its own Results/Figure and the 2013 Figure 1.'}, {'url': 'https://www.ncbi.nlm.nih.gov/books/NBK595073/table/appc.tab1/', 'observation': 'AHRQ peer review disposition explicitly discussed non-random allocation of fractionation; design limitation as prior and not presented as a novel general finding.'}, {'url': 'https://pubmed.ncbi.nlm.nih.gov/35641349/', 'observation': 'Contemporaneous commentary accompanies Hall 2022; the Clinical commentary and existing interpretation are distinct from the specifically checked counts.'}, {'url': 'https://www.estro.org/About/Newsroom/Newsletter/Read-it-before-your-patients/Chemoradiotherapy-in-muscle-invasive-bladder-cance', 'observation': 'ESTRO explicitly reprints the mature abstract with 218 and the original arm sizes; it is a propagation record, not an independent cohort.'}, {'url': 'https://uroweb.org/guidelines/muscle-invasive-and-metastatic-bladder-cancer/chapter/disease-management', 'observation': 'EAU correctly attributes the six 10-year effect cells to the 57-study review and discusses where completed randomized direct comparison is unavailable; no priority claim for identifying the data source itself.'}, {'url': 'https://raw.githubusercontent.com/enaiq/med/main/reports/round-65/nmibc-resection-evidence/report-zh.md', 'observation': 'Earlier NMIBC resection/surveillance study and stage-specific practice, independent of confirmed muscle-invasive chemoradiation.'}],
  'coverage':'Exact-string search of three dated public catalogues plus targeted, indexed DOI/number and correction web searches, with separately verifiable PubPeer search routes. Known issue and public reproduction of figures not presented as new. These searches do not establish comprehensive absence of prior discussion.',
  'repository_dedup':'Live untruncated enaiq/med main tree c12b819e41f8ce627ac68de1e8ce14ba112c2ebe26d037bc3fe5ebfed30bedd1, 3718 paths. R10/53 public bladder transcriptomics and R65 NMIBC resection distinguished; all known bladder case directories searched.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
