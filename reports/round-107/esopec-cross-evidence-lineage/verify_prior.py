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
keys=['10.19401/j.cnki.1007-3639.2022.07.001','10.1186/s12885-016-2564-y','10.1056/nejmoa2409408','10.1200/jco-25-00948','nct02509286','esopec','10.1016/j.esmoop.2025.104134','10.1016/s2468-1253(23)00243-1','neo-aegis','2011-001858-28']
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
repo={'tree_sha':'42abeaec7edeb876b77fbaa05df0e9508ab18ebbf9923f225fd9176354b60b04','entries':4958,
    'earlier_reports_read':{
      'reports/round-05/esophageal-guideline-staging/report-zh.md':'National Chinese-language / English staging and care text, different named documents and evidence locations.',
      'reports/round-06/gastric-guideline-rules/report-zh.md':'The older archive is screening and response definitions, not the specified ESOPEC and NEO-AEGIS fields.',
      'reports/round-14/gastric-surgery-trial-chain/report-zh.md':'Different randomized trials and primary surgical comparisons.',
      'reports/round-46/gastric-perioperative-enrollment-endpoints/README.md':'ASTRUM-006 and MATTERHORN, not ESOPEC or NEO-AEGIS.'}}
if a.tree_file:
    refs=json.loads(a.tree_file.read_text());assert refs['sha']==repo['tree_sha'] and len(refs['tree'])==repo['entries'] and not refs['truncated']
    repo['identifier_path_counts']={k:sum(k in x['path'].casefold() for x in refs['tree']) for k in keys}
d={'checked_utc':'2026-12-20','public_catalogue_date':'2026-12-19 UTC frozen available public exports' if a.cache_dir else 'live',
   'catalogues':tables,'repository':repo,
   'queries':[
      'site:pubpeer.com "10.1056/NEJMoa2409408" and separately "10.1016/j.esmoop.2025.104134"',
      '"ESOPEC" "104134" "non-inferior" error OR correction "NEO-AEGIS" 1.16',
      '"non-inferior" "NEO-AEGIS" "1.16" ESMO criticism corrigendum',
      '"2022.07.001" ESOPEC 胃癌 勘误 OR 更正 "FOLT"',
      '"ESOPEC" "carboplatin and docetaxel" NCI error; ESOPEC "192" "179" "374" PDQ'],
   'index_scope':'The inspected public catalogues and indexed discussion searches supplied no earlier flag of the specific China Oncology row/text, PDQ arm components/counts, or the named ESMO passage against the registered statistical boundary. Search indexes and catalogue snapshots are not a guarantee about unindexed, later, or private communications.',
   'prior_known':[
      {'url':'https://ascopubs.org/doi/10.1200/JCO-25-01552','detail':'Publication discussing ESOPEC recurrence comparisons and endpoint comparability; contextual prior work, not presented as a new observation.'},
      {'url':'https://doi.org/10.3389/fonc.2026.1887422','detail':'Prior review of trial design, enrollment and limitations; explicitly separate the published NEO-AEGIS trial-design history from the current audit of the ESMO wording.'},
      {'url':'https://www.clinicaltrialsregister.eu/ctr-search/trial/2011-001858-28/results','detail':'NEO-AEGIS registry already declares the noninferiority inconclusive; this is the primary comparison source, not a newly discovered trial result.'},
      {'url':'https://www.sohu.com/a/815686152_121123708','detail':'Syndicated Chinese summary repeats the Conference report wording; counts as the same text, not an independent source.'}]}
print(json.dumps(d,ensure_ascii=False,indent=2))
