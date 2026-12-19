#!/usr/bin/env python3
"""Frozen exact-identifier check of the three public catalogue files, with manual scope."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
ids=['10.3760/cma.j.cn112137-20250427-01064','10.1038/s41591-022-02115-4','10.1038/s41591-024-03254-6','10.1056/nejmoa2200075','10.1038/s41591-025-03579-w','10.1200/jco.2024.42.16_suppl.108','10.12019/j.issn.1671-5144.2022.05.005','10.1016/j.annonc.2026.05.001','actrn12615000381583','umin000039205','drks00018695']
S=[('blacklight.csv','https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv'),('msosupp.csv','https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'),('msorng.csv','https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv')]
p=argparse.ArgumentParser();p.add_argument('--cache-dir',type=Path);a=p.parse_args()
def file(q):
 f,u=q
 try:
  if a.cache_dir:b=(a.cache_dir/f).read_bytes()
  else:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 quantitative audit'}),timeout=17) as res:b=res.read()
  s=b.decode('utf-8-sig')
  return (f,{'url':u,'date':'2026-12-19 UTC same-day archive' if a.cache_dir else 'live','sha256':hashlib.sha256(b).hexdigest(),'rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),'exact_occurrences':{i:s.casefold().count(i) for i in ids}})
 except Exception as e:return (f,{'url':u,'status':'unavailable','error':str(e)})
manual={
'checked':'2026-12-19 UTC',
'workflow_reference':'https://science.caseyhandmer.com/alzheimers/',
'repository_read':{'path':'reports/round-49/crc-ctdna-find-dynamic/report-zh.md','sha':'781fb6ab2cfa6a837a4d8fcdf712570352a82f82a67b855c35de51fc95701312','dedup':'The file explicitly covers FIND, DYNAMIC II 2-year RFS/NI in a different 2025 surgical consensus, DYNAMIC-III NI margin, GALAXY as an observational design. These are not counted as new. The different Feng paper’s [47] exact mis-citation, original source graphic/table and 5-year trajectories of DYNAMIC II, EOT average vs median and use denominators are the new scope.'},
'also_read':['reports/round-41/overview-zh.md','reports/round-50/overview-zh.md','reports/round-55/mced-validation/report-zh.md','reports/round-65/overview-zh.md','reports/round-66/overview-zh.md'],
'web_queries':['"10.1038/s41591-025-03579-w" "2.31" "2.51" PubPeer correction retraction erratum 2.45','"10.3760/cma.j.cn112137-20250427-01064" "6.59" "03254-6" 勘误 更正 PubPeer','site:pubpeer.com "s41591-025-03579-w" OR "s41591-022-02115-4" OR "s41591-024-03254-6" OR "cma.j.cn112137-20250427-01064"','DYNAMIC Tie "1.02 to 9.05" "1.20" erratum 2024 2025 29 variants "29.76" correction'],
'pubpeer_direct_queries':['https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:6]],
'pubpeer_scope':'Only indexed results and reachable landing pages; no comprehensive availability claim.',
'known_before':{'GALAXY expanded report explicitly discloses its shared project, previous publication and observational selection':'https://pmc.ncbi.nlm.nih.gov/articles/PMC11564113/','JAMA published 2026 review correctly notes 32 vs 6 with 5-year RFI; no discovery claim for those estimates':'https://jamanetwork.com/journals/jama/fullarticle/2852626','2026 European review describes early termination and distinction between AIO/ABCSG ITT and PP already':'https://academic.oup.com/gastro/article/doi/10.1093/gastro/goag120/9136897','published ASCO 2024 first disclosure is a separate version, not a new trial':'https://ascopubs.org/doi/10.1200/JCO.2024.42.16_suppl.108'},
'limit':'Specific DOI/date search, not all possible public venues. Findings consist of checkable source shifts and conflicting displayed fields.'}
with ThreadPoolExecutor(max_workers=3) as e:
 print(json.dumps({'catalogues':dict(e.map(file,S)),'manual':manual},ensure_ascii=False,indent=2))
