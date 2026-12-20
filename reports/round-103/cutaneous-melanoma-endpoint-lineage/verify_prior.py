#!/usr/bin/env python3
"""Exact identifier coverage for the public forensic and repository searches."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
KEYS=sorted(x.casefold() for x in [
 '10.13267/j.cnki.syzlzz.2026.001','10.1038/s41591-022-01851-x',
 '10.1038/s41591-025-04158-9','10.1200/JCO.23.02355',
 '10.1038/s41591-023-02583-2','10.1007/s11523-026-01221-4',
 '10.1016/S0140-6736(22)00562-1','10.1016/S1470-2045(22)00559-9',
 'NCT02977052','NCT03553836','NCT04099251'])
CAT={
 'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
 'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'}
P=argparse.ArgumentParser()
P.add_argument('--cache-dir', type=Path)
P.add_argument('--tree-file', type=Path)
args=P.parse_args()
def get(e):
 n,u=e
 try:
  if args.cache_dir: b=(args.cache_dir/n).read_bytes()
  else:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 public evidence audit'}),timeout=15) as h:
    b=h.read()
  s=b.decode('utf-8-sig')
  return n,{'url':u,'snapshot':'2026-12-19 UTC public cached export' if args.cache_dir else 'live',
       'rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),
       'sha256':hashlib.sha256(b).hexdigest(),'exact_counts':{z:s.casefold().count(z) for z in KEYS}}
 except Exception as z:
  return n,{'url':u,'status':'unavailable','reason':str(z)}
with ThreadPoolExecutor(max_workers=3) as pool:
 cat=dict(pool.map(get,CAT.items()))
terms=['prado','keynote-716','checkmate-76k','cutaneo','10.13267/j.cnki.syzlzz.2026.001','nct02977052','nct03553836','nct04099251']
prior={'date':'2026-12-20 UTC','catalogs':cat,
 'public_queries':[
  'site:pubpeer.com "10.13267/j.cnki.syzlzz.2026.001" OR "10.1038/s41591-022-01851-x" OR "10.1007/s11523-026-01221-4"',
  '"PRADO" "total cohort" "92" "85%" correction erratum endpoint figure 4 Reijers',
  '"KEYNOTE-716" "969" "483" FDA correction "treated with KEYTRUDA" FDA label erratum',
  '"10.1007/s11523-026-01221-4" "KEYNOTE-717" "post hoc" correction OR academic audit OR erratum OR PubPeer'],
 'pubpeer_recheck_addresses':['https://pubpeer.com/search?q='+quote(a,safe='') for a in KEYS],
 'public_query_scope':'Indexed searches found source articles, not a corresponding discussion of these exact fields. Direct PubPeer results were inaccessible through the available reader; this is limited evidence.',
 'known_explicit_precedent':[
  {'doi':'10.1038/s41591-022-01851-x','scope':'Original PRADO reports its branch and total, Fig. 4 eligibility and feasibility rule. The new proposition is the unstratified Chinese 90-person reproduction and separation of two graph clocks from the total-cohort narrative.'},
  {'doi':'10.1038/s41591-025-04158-9','scope':'Same 99-person PRADO extension updated five-year observations; separate time and cohort definitions from the original 24-month dataset.'},
  {'doi':'10.1007/s11523-026-01221-4','scope':'Current verification subjects are labels and exact Table S1 inputs, not an original observation of the difference in RFS or DMFS definitions; its own discussion already disclosed both.'},
  {'doi':'10.1038/s41591-023-02583-2','scope':'CheckMate-76K primary article disclosed a sensitivity omitting new primary tumors. The conditional transfer and rounding envelope were independently recalculated here.'}],
 'repository':{'tree':'ae1a23be0cc94e02278a1bc2b7489abaf7a9d6f2aafe2a7d5622ff021fdf88d3',
    'entries':4778,'truncated':False,'exact_path_keys':terms,
    'related_reports_actually_read':[
      'reports/round-25/acral-melanoma-provenance/report-zh.md',
      'reports/round-39/melanoma-external-replication-and-cox-audit/report-zh.md',
      'reports/round-44/mucosal-melanoma-trial-identity/README.md',
      'reports/round-48/melanoma-immunotherapy-provenance/REPORT.md',
      'reports/round-68/melanoma-clnd/report-zh.md'],
    'distinction':'Acral tissue, advanced immunotherapy expression, mucosal trials and the MSLT-II/DeCOG positive-sentinel-node surgery differ from the stated PRADO and stage IIB/IIC trial evidence.'}}
if args.tree_file:
 j=json.loads(args.tree_file.read_text())
 assert j['sha']==prior['repository']['tree'] and len(j['tree'])==prior['repository']['entries'] and j['truncated']==False
 prior['repository']['exact_path_counts']=[sum(a in p['path'].casefold() for p in j['tree']) for a in terms]
print(json.dumps(prior,ensure_ascii=False,indent=2))
