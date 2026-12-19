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
IDS=['10.3892/ol.2015.4065', '10.2147/cmar.s215537', '10.3779/j.issn.1009-3419.2016.09.13', '10.1016/s0140-6736(05)66984-x', '10.1200/jco.2009.26.4655', '10.1093/jnci/djq535', '10.1093/jnci/djq525', '10.1200/jco.2010.29.5055', '10.1200/jco.2011.35.7970', 'isrctn27163214', 'nct00003014', '10.1200/jco.21.01199', 'isrctn65987321', 'nct00589537', '10.1111/his.13667', '10.1093/annonc/mdw164', '10.1186/1748-717x-6-90', 'pmc5972958', 'pmc6698585']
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
 'queries':['"1,447" "1,477" "seminoma" Oliver 2011 typo error correction', '"0.7%" "3.5%" Oliver 2011 "negative" "seminoma" typo error correction', 'site:pubpeer.com "10.3892/ol.2015.4065" OR "10.2147/CMAR.S215537" OR "10.1200/JCO.2009.26.4655"', '"10.2147/CMAR.S215537" "correction" OR "erratum" OR "pubpeer" figure testicular seminoma', '"10.3892/ol.2015.4065" "correction" OR "pubpeer" OR "erratum" seminoma', '"10.1200/JCO.21.01199" erratum correction sample bilateral Chinese trial', '"原发性纵隔精原细胞瘤伴纵隔肉瘤" 勘误 OR 更正 "改良根治睾丸切除术" 勘误'],
 'pubpeer_search_urls':['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS],
 'already_published':[{'url':'https://pubmed.ncbi.nlm.nih.gov/21282532/','observation':'TE19 editorial was indexed as a comment; noninferiority design and interpretation were publicly discussed. No general priority claimed.'},{'url':'https://pubmed.ncbi.nlm.nih.gov/21670458/','observation':'The published letter and trialists’ response concern carboplatin, renal assessment and the contralateral GCT interpretation. Clinical controversy predates this report.'},{'url': 'https://pubmed.ncbi.nlm.nih.gov/21212385/', 'observation': 'MRC overview incorporates the same TE19 trial in the three-trial set and reports the positive HR/NI interpretation; not new participant or replication evidence.'}, {'url': 'https://uroweb.org/guidelines/testicular-cancer/chapter/disease-management', 'observation': 'EAU references both radiotherapy/carboplatin and self-selected SWENOTECA follow-up; existing clinical recommendations and distinction are prior art.'}, {'url': 'https://pubmed.ncbi.nlm.nih.gov/27052649/', 'observation': 'Original has an indexed letter/comment with DOI 10.1093/annonc/mdw187 on risk-adapted management. Comparison of individual within-arm and across-arm summaries is scoped as teaching re-use, rather than claiming prior methodological debate never occurred.'}, {'url': 'https://mdt.urocancer.org/Uploads/Download/2020-06-20/5eed8b53c1242.pdf#page=79', 'observation': 'Chinese slides already quote correct values for the randomised 5-year RFR and contralateral GCT risk. Formal summary endpoint expansion is the specific item audited.'}, {'url': 'https://raw.githubusercontent.com/enaiq/med/main/reports/round-41/tgct-lineage/report-zh.md', 'observation': 'Existing audit concerns transcriptomics and testicular germ cell tumour stage IS, not the distinct stage I treatment trials, Dong survival figure, or Chen clinic cohort.'}],
 'coverage':'Three bounded publication snapshots; indexed DOI/number/erratum searches and recheckable PubPeer links, not a proof of exhaustive novelty. Signed interval and total could be seen side-by-side in previous published original pages, but exact searches returned contextual studies and reprints rather than a separately documented integrity finding.',
 'repository_dedup':'Live public enaiq/med main at R77 start 8c9ecc2ac0e57adc5ac1adf7b58be5fd3ee2e1d6f3c5a57b7e88d294ff3c722b; full untruncated tree 3667 paths. Round 41 TGCT transcriptomics was read; R74–76 actual report directories checked.'}
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
