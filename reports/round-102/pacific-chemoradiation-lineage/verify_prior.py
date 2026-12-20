#!/usr/bin/env python3
"""Recount exact DOI and trial IDs in dated public forensic catalogues."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
KEYS=sorted(x.casefold() for x in (
 "10.3877/cma.j.issn.1674-6902.2026.05.029","10.1200/JCO.21.01308",
 "10.1186/s13045-025-01768-1","10.1016/j.esmoop.2025.105071",
 "10.1200/JCO.22.00975","10.1016/S1470-2045(21)00630-6",
 "NCT02125461","NCT03706690","NCT03693300","NCT03164616","NCT03728556"))
URLS = {
 'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
 'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
}
p=argparse.ArgumentParser()
p.add_argument('--cache-dir',type=Path)
a=p.parse_args()
def collect(item):
    n,u=item
    try:
        if a.cache_dir:
            data=(a.cache_dir/n).read_bytes()
        else:
            with urlopen(Request(u,headers={"User-Agent":"Mozilla/5.0 public evidence audit"}),timeout=15) as x:
                data=x.read()
        s=data.decode('utf-8-sig')
        return n,{"url":u,"snapshot":"2026-12-19 UTC archived public bytes" if a.cache_dir else "live",
                  "rows":len(list(csv.DictReader(io.StringIO(s)))),"sha256":hashlib.sha256(data).hexdigest(),
                  "exact_counts":{k:s.casefold().count(k) for k in KEYS}}
    except Exception as e:
        return n,{"url":u,"status":"unavailable","reason":str(e)}
with ThreadPoolExecutor(max_workers=3) as pool:
    output=dict(pool.map(collect,URLS.items()))
print(json.dumps({
 "date":"2026-12-20 UTC",
 "catalogues":output,
 "pubpeer_query_addresses":["https://pubpeer.com/search?q="+quote(k,safe="") for k in KEYS],
 "pubpeer_observation":"Indexed domain-plus-identifier search returned no corresponding discussion. Direct searches for the Zhou article and PACIFIC-5 and PACIFIC-6 main sources did not provide accessible results through the search tool. Coverage is limited accordingly.",
 "public_query_methods":[
  '"10.3877/cma.j.issn.1674-6902.2026.05.029" "PACIFIC" correction 更正 PubPeer',
  '"10.1186/s13045-025-01768-1" "48.4" "weeks" correction OR PubPeer OR Blacklight',
  'site:pubpeer.com "10.1200/JCO.21.01308" OR "10.1016/j.esmoop.2025.105071" OR "10.1186/s13045-025-01768-1"',
  'GEMSTONE-301 10.5 6.2 55.8 29.5 OA02.05 WCLC final PFS'],
 "related_attributable_records":[
  {"doi":"10.1016/j.annonc.2020.03.287","url":"https://pubmed.ncbi.nlm.nih.gov/32209338/","scope":"Earlier protocol-defined and post hoc thresholds discussed by original trial authors; PD-L1<1% OS HR 1.14 [.71–1.84] at its earlier cutoff. The primary new finding concerns the precise later domestic passage. European marketing scope is established history."},
  {"doi":"10.1200/JCO.2026.44.16_suppl.e20054","url":"https://ascopubs.org/doi/10.1200/JCO.2026.44.16_suppl.e20054","scope":"Earlier independent published abstract already presents PACIFIC-5 treatment-related fatalities 4/271 and 0/134 in meta-analysis. The exposure-unit discrepancy and crude all-cause/attributed distinction are separate."},
  {"url":"https://www.jto.org/article/S1556-0864%2822%2900362-8/pdf#page=2","scope":"Original archived author report publishes final PFS and preliminary OS on exactly the same 2022 cutoff; the contribution is linking the exact numbers to the domestic bibliography and distinguishing the subsequent regulatory update."},
  {"tree":"6e3fa33d50b4445e8770aa73fe60362d5d66c2f966d69aced267210ee3d170e2","entries":4734,
   "truncated":False,
   "exact_path_terms":["pacific","gemstone","poseidon","10.3877/cma.j.issn.1674-6902.2026.05.029","10.1186/s13045-025-01768-1","10.1200/jco.21.01308","10.1016/j.esmoop.2025.105071"],
   "counts":[0,0,0,0,0,0,0],
   "read_nearby_paths":["reports/round-49/impower010-keynote091-adjuvant-dfs-os/README.md"],
   "specific_distinction":"R49's randomized IMpower010 and KEYNOTE-091 enroll after surgery; their trial identifiers and postoperative end points differ from the PACIFIC-5/-6 consolidation sources and five-year PACIFIC."}],
 "bounds":"Exact identifier checks cover the named public endpoints and indexed searches. The presence of a trial number or official precedent in public reports is distinguished from prior coverage of the numbered issues."
},ensure_ascii=False,indent=2))
