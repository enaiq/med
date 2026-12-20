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
keys=['10.1056/nejmoa2415434','nct03765918','keynote-689','nct02358031','10.3760/cma.j.cn115330-20250619-00322','245108','125514s191lblcorrected','761495s000lbl']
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
repo={'tree_sha':'516fe36d9af55491d97bc5856784f68380e836ce81acc4ccba03d20ec6e8fd6a','entries':4908,
    'earlier_reports_read':{
      'reports/round-34/oral-screening-lineage/report-zh.md':'Local oral screening and pathologic diagnosis, not perioperative immunotherapy',
      'reports/round-49/impower010-keynote091-adjuvant-dfs-os/README.md':'Different lung cancer trial populations and registry IDs',
      'reports/round-76/larynx-preservation-provenance/report-zh.md':'RTOG 91-11, GORTEC 2000-01 and TAX324 larynx preservation trial sources',
      'reports/round-105/keynote-a18-stage-cutoffs/report-zh.md':'KEYNOTE-A18 explicitly a different cervical chemoradiation trial'}}
if a.tree_file:
    refs=json.loads(a.tree_file.read_text());assert refs['sha']==repo['tree_sha'] and len(refs['tree'])==repo['entries'] and not refs['truncated']
    repo['identifier_path_counts']={k:sum(k in x['path'].casefold() for x in refs['tree']) for k in keys}
d={'checked_utc':'2026-12-20','public_catalogue_date':'2026-12-19 UTC frozen available public exports' if a.cache_dir else 'live',
   'catalogues':tables,'repository':repo,
   'queries':[
      'site:pubpeer.com "NEJMoa2415434" OR "10.3760/cma.j.cn115330-20250619-00322" OR "NCT03765918"',
      'site:blacklight.science OR site:metascienceobservatory.org "KEYNOTE-689" OR "NEJMoa2415434" OR "03765918"',
      '"NEJMoa2415434" "correction" erratum retraction Uppaluri KEYNOTE-689',
      '"KEYNOTE-689" "NCT02358031" "incorrect" OR "typo" OR "registration number" and "243" "234" EMA table 22'],
   'index_scope':'No exact prior public flag of the FDA cross-version identity plus EMA Table 22 and mixed adjuvant denominators was visible in those searches. PubPeer coverage is the search index, not a guarantee regarding hidden, unindexed or newly published discussions.',
   'prior_known':[
      {'url':'https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/125514s191lblCorrected.pdf#page=111','detail':'The October 2026 IV text already has the correct identifying digits, with duplicate NCT, and current DailyMed corrects the display. Neither is a new correction by this audit.'},
      {'url':'https://www.ema.europa.eu/en/documents/variation-report/keytruda-vr-0000245108-epar-assessment-report-variation_en.pdf#page=63','detail':'The regulator already described amendment 08, asymmetric ascertainment and the extreme sensitivity estimate.'},
      {'url':'https://www.ons.org/publications-research/voice/news-views/06-2025/fda-approves-neoadjuvant-and-adjuvant-pembrolizumab','detail':'Existing 2025-06-13 reproduction of the wrong reference; not itself an earlier discussion that identified the error.'},
      {'url':'https://onco.cc/newsletter/2026-11-19/','detail':'This newsletter openly corrected its own summary treating the 682 CPS-positive total as one arm and other separate wording. Its correction does not identify the EMA 243 vs 234 entry or the cross-release registry collision.'}]}
print(json.dumps(d,ensure_ascii=False,indent=2))
