#!/usr/bin/env python3
"""Frozen exact-identifier check of the three public catalogue files, with manual scope."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
ids=['10.19401/j.cnki.1007-3639.2022.12.003','10.19401/j.cnki.1007-3639.2022.12.004','10.1002/cnr2.1958','10.1007/s10238-023-01107-z','10.1056/nejmoa1613210','10.1001/jamasurg.2022.2055','10.1200/jco.18.02306','10.1016/s1470-2045(16)00141-8','nct00297895','nct02434107']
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
 'repository_periods_particularly_checked':['reports/round-25/acral-melanoma-provenance/','reports/round-39/melanoma-external-replication-and-cox-audit/','reports/round-44/mucosal-melanoma-trial-identity/','reports/round-48/melanoma-immunotherapy-provenance/','reports/round-51/phenix-sentinel-node/','latest rounds 62–67 (all folder titles)'],
 'repository_scope':'Other melanoma subtypes and immunotherapy provenance, and different cancer’s sentinel group, are distinct from melanoma CLND and the FUSCC publication chain.',
 'queries':['"10.19401/j.cnki.1007-3639.2022.12.004" 勘误 PubPeer','"10.19401/j.cnki.1007-3639.2022.12.003" correction 勘误','"10.1002/cnr2.1958" "Clark" correction PubPeer','"10.1007/s10238-023-01107-z" correction PubPeer Zhong relapse 0.515','"10.1001/jamasurg.2022.2055" correction "ulceration" PubPeer','"Therapeutic Value of Sentinel Lymph Node Biopsy" correction "90.5" 83.2','"10.1200/JCO.18.02306" "erratum" correction ".87" ".65" Leiter'],
 'pubpeer_exact_links':['https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:8]],
 'known_before':[
   {'what':'JAMA Surgery September 2022 author name correction; the relevant estimates remain printed in the corrected full text','doi':'10.1001/jamasurg.2022.4558'},
   {'what':'5-year P=.87 is already reprinted outside China in the 2020 systematic review and 2024 Japanese journal review; the older periodical reprint is described as part of the propagation, not as an original independent error.','doi':['10.1186/s42047-020-00083-y','10.1111/1346-8138.17086']},
   {'what':'NICE already evaluated trial design, cross-over and bias; these are positive controls and not claimed as findings.','url':'https://www.ncbi.nlm.nih.gov/books/NBK588627/'}
 ],
 'scope':'Three named export lists and exact web queries. The lists primarily concern RNG or supplementary files. Their coverage does not establish priority for all research-integrity discussions.'
}
with ThreadPoolExecutor(max_workers=3) as e:
 print(json.dumps({'catalogues':dict(e.map(file,S)),'manual':manual},ensure_ascii=False,indent=2))
