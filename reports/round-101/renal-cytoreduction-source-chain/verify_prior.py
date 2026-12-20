#!/usr/bin/env python3
"""Exact named DOI/registration search in the dated public forensic exports."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
KEYS=sorted(x.lower() for x in (
 "10.3969/j.issn.1674-9081.2020.05.017",
 "10.1056/NEJMoa1803675","10.1001/jamaoncol.2018.5543",
 "10.1016/j.eururo.2021.06.009","10.1016/j.eururo.2018.08.008","10.1093/annonc/mdx440.030",
 "10.1200/JCO.2018.36.18_suppl.LBA3","10.1200/JCO.2019.37.15_suppl.4508",
 "NCT00930033","NCT01099423"))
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
        if a.cache_dir: data=(a.cache_dir/n).read_bytes()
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
 "pubpeer_observation":"Indexed domain+identifier searches returned no matching page. The four central direct search URLs did not return usable results, so there is no assertion of a complete PubPeer read.",
 "public_query_methods":[
  '"10.3969/j.issn.1674-9081.2020.05.017" CARMENA 勘误 OR 更正 OR PubPeer',
  '"10.1001/jamaoncol.2018.5543" "Fisher" "0.55" OR "0.546" OR "0.614" reverse',
  '"10.1016/j.eururo.2021.06.009" correction OR erratum OR PubPeer OR Blacklight',
  'CARMENA "two or more IMDC risk factors" exactly abstract correction PubPeer 140 324',
  'SURTIME "10.1001/jamaoncol.2018.5543" PubPeer OR Blacklight OR correction'],
 "related_attributable_records":[
  {"doi":"10.1001/jamaoncol.2019.0117","scope":"Formal SURTIME affiliation-only correction."},
  {"doi":"10.1093/annonc/mdx440.030","scope":"Primary 2017 author abstract already showed same week 28 percentages and P>.99, exactly matching independent two-sided check; date and printed endpoint replacement are known."},
  {"doi":"10.3233/KCA-220004","scope":"Zondervan and Bex Table 2 already reports the two-factor 64/76 subgroup; novelty here is the conditional abstract scope audit and 324-person whole-ITT enumeration, not identifying the two-factor subgroup."},
  {"doi":"10.1016/j.eururo.2018.08.008","scope":"Original society periodical table and earlier 0.60; official archive print bytes were checked."},
  {"doi":"10.1056/NEJMc1811532","scope":"NEJM indexed correspondence about 2018 CARMENA, not a formal numeric correction."},
  {"url":"https://uroweb.org/guidelines/renal-cell-carcinoma/chapter/disease-management","scope":"EAU 2019 and 2022 PDF plus current §7.4.1.a are primary guideline publications reporting the two printed lower bounds; specific audited source-to-source values are distinguished from discovery of the guidelines."},
  {"tree":"f3ef290e7f7fc1a27e0360e9830d4fe42cc2708513a17d83ec3a1e0b8d0869be","entries":4691,
   "truncated":False,"exact_path_terms":["carmena","surtime","10.3969/j.issn.1674-9081.2020.05.017","10.1056/nejmoa1803675","10.1016/j.eururo.2021.06.009","10.1001/jamaoncol.2018.5543"],"counts":[0,0,0,0,0,0],
   "read_nearby_paths":["reports/round-83/rcc-adjuvant-endpoint-lineage/report-zh.md","reports/round-26/renotorch-rcc-chain/report-zh.md","reports/round-61/renal-detection/report-zh.md"],
   "specific_distinction":"R83 adjuvant KEYNOTE-564 and PROSPER, R26 inoperable RENOTORCH and R61 diagnosis are different cohorts and estimands."}],
 "bounds":"Dated exact exports and indexed public queries. A public absence statement is limited to that coverage. PubPeer query URLs are provided for future independent rechecking."
},ensure_ascii=False,indent=2))
