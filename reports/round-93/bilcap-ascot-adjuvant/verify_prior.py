#!/usr/bin/env python3
"""Compare exact trial/article IDs with bounded public integrity inventories."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
IDS=[s.casefold() for s in [
 '10.3760/cma.j.cn115610-20220829-00476','10.3760/cma.j.cn115610-20250106-00010',
 '10.1016/S1470-2045(18)30915-X','10.1200/JCO.21.02568',
 '10.1200/JCO.2022.40.4_suppl.382','10.1016/S0140-6736(22)02038-4',
 '10.1200/JCO.2024.42.16_suppl.4119','10.1200/JCO-26-00017',
 '10.1016/j.esmoop.2024.103647','10.1097/CM9.0000000000003258',
 'UMIN000011688','NCT00363584','2005-003318-13']]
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
 'search_queries':[
   '10.3760/cma.j.cn115610-20220829-00476 0.028 71.1 61.6 更正 勘误',
   '原发性肝癌诊疗指南之肝内胆管癌诊疗中国专家共识 附录4 JCOG1202 71.1 61.6',
   '10.3760/cma.j.cn115610-20250106-00010 ASCOT 52.2 64.1 Lancet reference 196',
   'ASCOT 57.2% 50.9% ESMO correction 10.1016/j.esmoop.2024.103647',
   'JCOG1202 ASCOT 0.0187 0.019 0.01 215 48.4 correction 4119 JCO-26-00017',
   'site:pubpeer.com BILCAP 30922733 OR 10.1200/JCO.21.02568',
   'site:pubpeer.com ASCOT JCOG1202 10.1016/S0140-6736(22)02038-4 OR 10.1200/JCO-26-00017 OR 10.1016/j.esmoop.2024.103647'],
 'known':[
   {'url':'https://pubmed.ncbi.nlm.nih.gov/30952558/','scope':'BILCAP publisher correction e242 is indexed; full correction language not independently acquired.'},
   {'url':'https://pubmed.ncbi.nlm.nih.gov/30922733/','scope':'Prespecified ITT, augmented sensitivity and PP distinction already disclosed by the authors. New item here is the Chinese printed cross-field correspondence.'},
   {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC11846564/','scope':'Pan-Asian correction publishes an update to first-line recommendation 4a and Figure 1; ASCOT adjuvant RFS discrepancy is outside the listed corrections.'},
   {'url':'https://tcr.amegroups.org/article/view/90955/html','scope':'Prior ASCOT editorial gives both correct RFS points and P=.088; it is a positive check rather than a preexisting description of the Chinese consensus fields.'}],
 'coverage':'Exact DOI and registry strings in three public inventories, plus date-bounded targeted indexed PubPeer and publisher searches; absence of search results does not imply worldwide priority.',
 'med_dedup':'Read nontruncated Git tree 3195c6ebeec1ea93ba1dc2bf6091e264813d5e786922870f0d35f5f644b8b78c (4354 entries) and actual reports/round-36/biliary-topaz-keynote-provenance (advanced first line) and reports/round-86/cca-tissue-provenance (expression cohorts). Different trials and fields.'
}
with ThreadPoolExecutor(max_workers=3) as x:
 print(json.dumps({'catalogues':dict(x.map(calc,CAT)),'manual':m},ensure_ascii=False,indent=2))
