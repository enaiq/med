#!/usr/bin/env python3
"""Count exact case-folded identifiers in bounded public prior-disclosure inventories."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
ids=sorted(x.casefold() for x in [
 '10.3760/cma.j.cn121090-20240430-00167','10.1200/JCO.22.00940','10.1200/JCO.21.02734',
 '10.3324/haematol.2018.194118','10.1182/blood-2018-09-874396','10.1186/s13045-020-00911-4',
 '10.1182/blood-2021-147897','10.1016/s1470-2045(21)00428-9','10.1016/s1470-2045(24)00282-1',
 '10.1038/s41375-024-02505-2','10.1007/s00277-024-05958-8',
 'NCT02076009','NCT02136134','NCT02541383','NCT01818752','NCT02252172','NCT03217812'])
catalogues={
 'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
 'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv'}
p=argparse.ArgumentParser(); p.add_argument('--cache-dir',type=Path)
a=p.parse_args()
def check(item):
 name,url=item
 try:
  if a.cache_dir: b=(a.cache_dir/name).read_bytes()
  else:
   with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 public evidence audit'}),timeout=20) as h: b=h.read()
  s=b.decode('utf-8-sig')
  return name,{'url':url,'snapshot':'2026-12-19 UTC archived public bytes' if a.cache_dir else 'live',
   'sha256':hashlib.sha256(b).hexdigest(),'rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),
   'exact_counts':{i:s.casefold().count(i) for i in ids}}
 except Exception as e: return name,{'url':url,'status':'unavailable','reason':str(e)}
with ThreadPoolExecutor(max_workers=3) as w: inventory=dict(w.map(check,catalogues.items()))
print(json.dumps({'search_date':'2026-12-19 UTC','inventories':inventory,
 'direct_pubpeer_queries':['https://pubpeer.com/search?q='+quote(i,safe='') for i in ids],
 'index_queries':[
 'site:pubpeer.com "10.3760/cma.j.cn121090-20240430-00167" OR "10.1200/JCO.22.00940" OR "10.1200/JCO.21.02734"',
 'POLLUX CASTOR "69.3" "25.4" "中位无进展生存" 共识 "勘误" 骨髓瘤',
 '"10.3760/cma.j.cn121090-20240430-00167" erratum correction "CLARION" "58.6" "NGF"',
 '"10.1186/s13045-020-00911-4" CLARION "10−6" next generation flow "15.7%"'],
 'prior_or_controls':[
 {'doi':'10.1186/s13045-020-00911-4','scope':'Burgos 2020 Table 2 already uses CLARION nominal 10^-6 with the same two numbers. It lists the original older POLLUX/CASTOR PFS releases, not their later TTNT numbers. The Chinese 2024 guideline itself cites this review as bibliography [30].'},
 {'doi':'10.1200/JCO.23.02162','scope':'JCO reply sometimes co-indexed under a different paper; original PubMed and official publisher identify it as a reply about Waldenström macroglobulinemia and not an erratum of the POLLUX endpoint.'},
 {'repository_tree':'0266ffd870f57f5e378f11add108fcd65a9cb7dd9d3757f6e531576f3695e725',
  'scope':'Read full R39 reports/round-39/mm-lepus-castor-provenance/report-zh.md and R44 reports/round-44/mm-lineage/report-zh.md. R39 considered LEPUS and the CASTOR population/line-of-therapy and crossover (87 patients in the final article), not the 2024 MRD table or its TTNT/PFS claims. R44 concerned myeloma array reuse and public randomized negative-control labels.'}],
 'bound':'These case-folded identifier counts and dated searches reflect bounded, incomplete public indices. Exact phase III source values and the pre-existing CLARION row are background, not claims of first disclosure.'},ensure_ascii=False,indent=2))
