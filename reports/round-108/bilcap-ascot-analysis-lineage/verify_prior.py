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
keys=['10.3760/cma.j.cn115610-20231212-00251','10.3760/cma.j.cn115610-20260613-00314','10.1016/s1470-2045(18)30915-x','isrctn72785446','2005-003318-13','10.1200/jco.21.02568','10.1016/s0140-6736(22)02038-4','jcog1202','10.1200/jco.2025.43.4_suppl.596']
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
repo={'tree_sha':'46740cd63e5a8d1e571a21214242e90f5e23a9b884683eb055a20892ed902161','entries':5008,
    'earlier_report_read':{
      'path':'reports/round-93/bilcap-ascot-adjuvant/report-zh.md',
      'match':'Same parent trials. Earlier exact findings concern the distinct 2022 Chinese ICC consensus, the Chinese 2025 hilar guideline, Pan-Asian guideline three-year RFS and truncation, and ASCOT five-year numerical reporting. Excluded from R108 novelty.',
      'r108_scope':'Shi et al. 2024 p192 with specifically labelled PP followed by 2022 ITT, new 2026 reprint sections, the French 324 endpoint contrast, and the three first-report subgroup interaction columns; these concrete locations were not in R93.'}}
if a.tree_file:
    refs=json.loads(a.tree_file.read_text());assert refs['sha']==repo['tree_sha'] and len(refs['tree'])==repo['entries']
    repo['identifier_path_counts']={k:sum(k in x['path'].casefold() for x in refs['tree']) for k in keys}
d={
  'checked_utc':'2026-12-20',
  'public_catalogue_date':'2026-12-19 UTC frozen available public exports' if a.cache_dir else 'live',
  'catalogues':tables,
  'repository':repo,
  'indexed_searches':[
     'site:pubpeer.com "BILCAP" "30915-X" Primrose',
     'site:pubpeer.com "JCOG1202" Nakachi "02038-4"',
     'site:pubpeer.com "20231212-00251" OR "20260613-00314"',
     'site:blacklight.science OR site:metascienceobservatory.org "BILCAP" OR "ISRCTN72785446" OR "JCOG1202"',
     '"20260613-00314" "BILCAP" 勘误 and "20231212-00251" 结局',
     '"BILCAP" "The primary outcome of the BILCAP trial was incorrectly defined" correction'
  ],
  'disclosed_before':[
    {'url':'https://www.asco.org/abstracts-presentations/58826','detail':'2011 original conference abstract mislabeled primary outcome; journal publisher note linked with the JCO article identifies it as known.'},
    {'url':'https://ascopubs.org/doi/10.1200/JCO.2011.29.15_suppl.4125','detail':'Publisher note already identifies wrong primary PFS label and original detectable-difference text; the note concerns a different publication, not the new China citations.'},
    {'url':'https://pubmed.ncbi.nlm.nih.gov/30952558/','detail':'2019 Lancet Oncology correction indexed; final article and the accepted version remain separate sources.'},
    {'url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7281170/','detail':'2020 Cancers review contains differently combined analysis labels/medians; it illustrates previous transmission, not the same 2024/2026 Chinese text. The broader mixed-label phenomenon is not claimed as novel.'},
    {'url':'https://github.com/enaiq/med/blob/main/reports/round-93/bilcap-ascot-adjuvant/report-zh.md','detail':'Earlier in-repository independent audit is explicitly excluded from new findings.'}
  ],
  'index_scope':'Catalogues and indexed discussions do not give complete coverage beyond this date. The original ITT/PP limitations are already published. Novelty is restricted to the inspected 2024/2026 citation sections and additional numerical comparisons.'
}
print(json.dumps(d,ensure_ascii=False,indent=2))
