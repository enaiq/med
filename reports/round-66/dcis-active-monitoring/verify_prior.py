#!/usr/bin/env python3
"""Bounded exact-identifier scan of the public catalogues and manual-search log."""
import argparse, csv, hashlib, io, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
ids=['10.1001/jama.2024.26698','10.1016/j.ejca.2023.113276','10.1016/j.ejca.2015.05.008','10.3760/cma.j.cn112137-20251218-03351','10.19401/j.cnki.1007-3639.2026.02.002','10.1016/j.ejca.2026.116283','10.1016/j.ejca.2026.116309','nct02926911','nct02492607','isrctn27544579','umin000028298']
urls=[
 ("Blacklight RNG","blacklight.csv","https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv"),
 ("Metascience Observatory supplementary-file scan","msosupp.csv","https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv"),
 ("Metascience Observatory RNG","msorng.csv","https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv")]
p=argparse.ArgumentParser();p.add_argument('--cache-dir',type=Path);a=p.parse_args()
def get(entry):
 k,f,u=entry
 try:
  if a.cache_dir:b=(a.cache_dir/f).read_bytes()
  else:
   with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 research integrity audit'}),timeout=17) as h:b=h.read()
  s=b.decode('utf-8-sig')
  return k,{'url':u,'snapshot_utc':'2026-12-19 (same-day shared archive)' if a.cache_dir else 'live', 'sha256':hashlib.sha256(b).hexdigest(),'data_rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),'exact_identifier_occurrences':{i:s.casefold().count(i) for i in ids}}
 except Exception as e:return k,{'url':u,'status':'unavailable','detail':str(e)}
manual={
 'checked_utc':'2026-12-19',
 'workflow_origin':'https://science.caseyhandmer.com/alzheimers/',
 'repository_read_by_exact_path':[
  'reports/round-22/breast-screening-comparison/report-zh.md',
  'reports/round-53/breast-axillary-deescalation/report-zh.md',
  'reports/round-63/breast-risk-reduction/report-zh.md',
  'reports/round-50/her2-adjuvant-endpoints/report-zh.md',
  'reports/round-64/overview-zh.md','reports/round-65/overview-zh.md'],
 'repository_scope_result':'Related report 63 addresses excised lesions entering the TAM-01 trial; R53 is axillary finding chain. The inspected reports do not address this COMET figure/denominator or the LORD intake survey citation.',
 'pubpeer_search':{'exact_queries':['https://pubpeer.com/search?q='+quote(i,safe='') for i in ids[:5]],'direct_status':'Search requests were not accessible from the hosted reader; no direct result count claimed.','public_web_index_query':'site:pubpeer.com "10.1001/jama.2024.26698" OR "10.1016/j.ejca.2023.113276" OR "cma.j.cn112137-20251218-03351" OR "1007-3639.2026.02.002"','indexed_observation':'No specific prior discussion surfaced in this public indexed search.'},
 'title_endpoint_queries':[
  '"10.1001/jama.2024.26698" "correction" PubPeer COMET duplication 3.1 2.31 6.00 confidence interval criticism',
  'COMET Hwang "665" "655" "4.82" error correction patient editorial active 3.1 2.31 6.00',
  '"03351" "LORD" 76 24 COMET 王昕 勘误 已发表的ITT PubPeer',
  '"10.1016/j.ejca.2023.113276" 377 76% 24% correction and 2026 LORD outcome'],
 'known_before':{
  'JAMA article information declares 2025-01-16 margin-text correction; original paper already reports nonadherence and ascertainment limitation':'https://jamanetwork.com/journals/jama/fullarticle/2828218',
  '2023 named preference dataset original and explicit nonrandom design':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10632767/',
  'LORD scheduled interim actual clinical event report':'https://doi.org/10.1016/j.ejca.2026.116283',
  'LORIS five-year presentation':'https://doi.org/10.1016/j.ejca.2026.116309'},
 'interpretation':'Publication correction and prior primary disclosures are separate from this cross-field audit; a finite index search does not establish absence of other discussion.'
}
with ThreadPoolExecutor(max_workers=3) as ex:
 print(json.dumps({'catalogues':dict(ex.map(get,urls)),'manual_search':manual},ensure_ascii=False,indent=2))
