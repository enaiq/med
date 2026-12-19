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
IDS=['10.3969/j.issn.1674-9081.2018.04.005', '10.1186/s12957-025-03932-w', '10.1200/jco.2010.28.15_suppl.507', '10.1200/jco.2012.45.2615', '10.1056/nejmoa040587', '10.19538/j.cjps.issn1005-2208.2022.02.03', '10.1016/s1470-2045(14)71221-5', '10.1056/nejmoa2207586', '10.13471/j.cnki.j.sun.yat-sen.univ(med.sci).2025.0218', 'isrctn95889329', 'pmc3691356', 'pmc12239254']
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
m={'search_date': '2026-12-19 UTC', 'queries': ['"10.3969/j.issn.1674-9081.2018.04.005" "63%" CALGB correction PubPeer', '"10.1186/s12957-025-03932-w" CALGB correction PubPeer "63%"', 'CALGB "63%" "61%" "98%" "96%" Chinese radiotherapy erratum "67%" 66%', 'site:pubpeer.com "s12957-025-03932-w" OR "JCO.2012.45.2615" OR "1674-9081.2018.04.005"', '"10.13471/j.cnki.j.sun.yat-sen.univ(med.sci).2025.0218" 更正 5.504 2.292', '"全乳放疗在70岁以上老年乳腺癌预后中的临床价值分析" 更正 勘误 "2.292"', '"65岁以上" "CALGB9343" "3.6" 乳腺 保乳 2022 中国实用外科 DOI'], 'already_published': [{'url': 'https://ascopubs.org/doi/10.1200/jco.2010.28.15_suppl.507', 'scope': 'ASCO 2010 source already prints the four early BCSS/OS numbers in its stated arm order and p=.015 for first recurrence. The novel observation being checked is the later source/arm/statistic reassignment in the two specified publications.'}, {'url': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3691356/', 'scope': '2013 result already states the different mature rates and significant recurrence. Original clinical result is prior evidence rather than a new discovery.'}, {'url': 'https://doi.org/10.19538/j.cjps.issn1005-2208.2022.02.03', 'scope': '2022 bibliographic source and publication reprint are the same document and counted once.'}], 'coverage': 'Scope: exact published identifiers in three bounded public inventories; indexed DOI/title, exact-number and correction/PubPeer queries. Returned original sources, independent correctly phrased reports, and republications; no focused matching correction or targeted published discrepancy surfaced. Coverage does not determine global priority or database presence outside the queried datasets.', 'repository_dedup': 'Untruncated current main tree 0ea6ee22da876406996cd327b8980c521fdd3545388403aefb3ee4ff5f89be87, 3,843 paths. Cross-checked R53 breast axillary surgical staging report (as opposed to RT omission) and nearby R47 CDK4/6, R62 breast-prognosis endpoint and threshold, R63 endocrine risk reduction, R67 prostate and R69 MRI paths; R43 meningioma RT has a different disease/indication.'}
m['pubpeer_search_urls']=['https://pubpeer.com/search?q='+quote(i,safe='') for i in IDS]
with ThreadPoolExecutor(max_workers=3) as pool:
 print(json.dumps({'catalogues':dict(pool.map(fetch,CAT)),'manual':m},ensure_ascii=False,indent=2))
