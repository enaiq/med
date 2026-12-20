#!/usr/bin/env python3
"""Exact identifier checks in the three dated public forensic catalogue exports."""
import argparse,csv,hashlib,io,json
from pathlib import Path
from urllib.request import Request,urlopen

p=argparse.ArgumentParser()
p.add_argument('--cache-dir',type=Path)
p.add_argument('--tree-file',type=Path)
a=p.parse_args()
keys=['10.13201/j.issn.2096-7993.2023.09.009','pmc10722117','10.1200/jco.20.03128','nct02254278',
      's0140-6736(18)32779-x','nct01302834','10.1200/jco.2016.68.3300',
      '10.1001/jamaoncol.2022.0615','nct03952585','10.3760/cma.j.cn113030-20251217-00467']
urls={
'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'}
t={}
for f,url in urls.items():
    if a.cache_dir:
        b=(a.cache_dir/f).read_bytes()
    else:
        with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 publication audit'}),timeout=20) as stream: b=stream.read()
    txt=b.decode('utf-8-sig')
    t[f]={'url':url,'rows':sum(1 for _ in csv.DictReader(io.StringIO(txt))),
          'sha256':hashlib.sha256(b).hexdigest(),'literal_key_counts':{k:txt.casefold().count(k) for k in keys}}
repo={'reference':'review/med-audits','pinned_reference':'89e9ddde21e728ddf26225de20423aae9d13310629be1c053f92b208177a569c',
      'entry_count':5104,'truncated':False,
      'literal_path_search':{'hn002':0,'hn005':0,'jco.20.03128':0,'32779-x':0,'2023.09.009':0,'e1308':0,'20251217-00467':0,'orator2':0},
      'read_neighboring_report_scopes':{
      'reports/round-40/hpv-endpoint-lineage/report-zh.md':'Prophylactic cervical HPV vaccines in randomized extended follow-up, distinct site and trial.',
      'reports/round-76/larynx-preservation-provenance/report-zh.md':'Nonidentical laryngeal preservation trials (RTOG 91-11, GORTEC and TAX 324).',
      'reports/round-106/keynote-689-evidence-lineage/report-zh.md':'Neoadjuvant plus adjuvant immunotherapy and NCT collision in resectable HNSCC.',
      'reports/round-109/head-neck-postoperative-provenance/report-zh.md':'Postoperative RTOG 0234, registry units, duplicate printed DOI and a different matched cohort.'}}
if a.tree_file:
    z=json.loads(a.tree_file.read_text())
    assert len(z['tree'])==repo['entry_count'] and not z['truncated']
    repo['independently_recounted_path_keys']={k:sum(k in x['path'].casefold() for x in z['tree']) for k in keys}
result={'checked_utc':'2026-12-20','catalogue_snapshot_utc':'2026-12-19' if a.cache_dir else 'live',
        'catalogues':t,'repo':repo,
        'known_public_records':[
          {'entry':'https://ascopubs.org/doi/full/10.1200/JCO.20.03128','scope':'The trial expressly labels 41.7% as distribution among first failures; the newly audited item is the different label and denominator in the downstream Chinese wording.'},
          {'entry':'https://ascopubs.org/doi/10.1200/JCO.2016.68.3300','scope':'Publisher note: 2017 correction of smoking operator, flowchart wording and table superscripts; treated as known prior.'},
          {'entry':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7194352/','scope':'Existing English review already repeats 40% lower with 2.35 versus 3.19; this prior occurrence is explicitly attributed.'},
          {'entry':'https://richtlijnendatabase.nl/richtlijn/hoofd-halstumoren/behandeling_bij_hht_2023/orofarynxcarcinoom/behandeling_hpv-positieve_orofarynx_tumoren_bij_hht.html','scope':'Dutch guideline also repeats the lower-40% phrase; cited as an object of comparison, not an independent trial.'}],
        'search_examples':['site:pubpeer.com "10.1200/JCO.20.03128" OR "10.13201/j.issn.2096-7993.2023.09.009" OR "S0140-6736(18)32779-X"',
        '"NRG-HN002" "41.7%" "5.9%" "局部复发率" 勘误',
        '"10.1200/JCO.20.03128" "Figure 2B" correction Yom',
        '"40% lower" "2.35" "3.19" RTOG 1016 recalculation correction',
        '"10.1200/JCO.2016.68.3300" E1308 correction 80 90'],
        'search_scope':'No separate public analysis of the same identified labels and exact recalculations surfaced in the searched subset; already printed examples and acknowledged corrections are tracked separately.'}
print(json.dumps(result,ensure_ascii=False,indent=2))
