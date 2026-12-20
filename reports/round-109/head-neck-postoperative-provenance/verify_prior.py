#!/usr/bin/env python3
"""Dated exact identifiers in public forensic catalogues and the public repository index."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request,urlopen

p=argparse.ArgumentParser()
p.add_argument('--cache-dir',type=Path)
p.add_argument('--tree-file',type=Path)
a=p.parse_args()
keys=['10.19401/j.cnki.1007-3639.2017.06.011','10.19401/j.cnki.1007-3639.2017.02.011','10.1186/s13014-022-02152-w','pmc9656079','10.1200/jco.2013.53.9163','10.1016/j.ijrobp.2007.07.024','rtog 0234','10.16781/j.cn31-2187/r.20230088','10.12259/j.issn.2095-610x.s20230223','10.3322/caac.21338']
urls={'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
      'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
      'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'}
tables={}
for f,url in urls.items():
    if a.cache_dir:
        b=(a.cache_dir/f).read_bytes()
    else:
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 publication integrity audit'}),timeout=20) as h: b=h.read()
    text=b.decode('utf-8-sig')
    tables[f]={'url':url,'rows':sum(1 for _ in csv.DictReader(io.StringIO(text))),
               'sha256':hashlib.sha256(b).hexdigest(),'identifier_counts':{k:text.casefold().count(k) for k in keys}}
repo={
 'reference':'review/med-audits','pinned_commit_and_tree_lookup':'480b1f18b5baf7b5f5d8fb4d9516e57072ea1e2f94a3ec95c847ed5e3ea35504',
 'entries':5057,'truncated':False,
 'verified_neighbor_sources':{
  'reports/round-76/larynx-preservation-provenance/report-zh.md':'Different RTOG 91-11, GORTEC 2000-01 and TAX324 preservation questions, not the postoperative records here.',
  'reports/round-106/keynote-689-evidence-lineage/report-zh.md':'Different trial and drug registry collision; no discussion of 2017 China Oncology page, Liu matched table or RTOG 0234 adverse events.',
  'reports/round-34/oral-screening-lineage/report-zh.md':'Different oral leukoplakia cohorts and screening evidence, not the unit error in 2017, trial adverse events or matched publication.'
 }
}
if a.tree_file:
    refs=json.loads(a.tree_file.read_text())
    assert refs['sha']==repo['pinned_commit_and_tree_lookup'] and len(refs['tree'])==repo['entries'] and not refs['truncated']
    repo['identifier_path_counts']={k:sum(k in x['path'].casefold() for x in refs['tree']) for k in keys}
prior=[
 {'entry':'https://doi.org/10.1016/j.annonc.2025.07.004','description':'Already published interaction reanalysis of RTOG 9501/EORTC 22931. It is not treated as a discovery in this report.'},
 {'entry':'https://www.redjournal.org/article/S0360-3016%2807%2901207-2/fulltext','description':'Already published up-to 10.6% and historical comparator; present findings concern the subsequent Chinese text and exact analysis objects.'},
 {'entry':'https://acsjournals.onlinelibrary.wiley.com/doi/full/10.3322/caac.21338','description':'Publication already notes a correction to the ASR definition in Table 3, separate from the Chinese transfer of Table 2 counts.'}
]
d={
 'checked_utc':'2026-12-20','catalogue_snapshots_utc':'2026-12-19' if a.cache_dir else 'live',
 'catalogues':tables,'repo':repo,'prior':prior,
 'search_examples':[
   'site:pubpeer.com "10.1186/s13014-022-02152-w"',
   'site:pubpeer.com "10.19401/j.cnki.1007-3639.2017.06.011" OR "10.1200/JCO.2013.53.9163"',
   '"10.1186/s13014-022-02152-w" correction "133" Liu "271/388"',
   '"2017.06.011" "2017.02.011" DOI 勘误 "术后辅助放化疗" OR "BRAF"',
   '"48.1/100 000" "26.4/100 000" 头颈 术后 勘误 2017.06.011'
 ],
 'index_scope':'No earlier public identification of these particular body/table positions and title mapping was visible in the audited index subset; the date and fixed repository snapshot define scope.'
}
print(json.dumps(d,ensure_ascii=False,indent=2))
