#!/usr/bin/env python3
"""Bounded public forensic inventories, exact case-folded DOI or trial IDs."""
import argparse, csv, hashlib, io, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
identifiers = sorted(s.casefold() for s in [
    '10.3760/cma.j.cn112152-20250212-00053', '10.19401/j.cnki.1007-3639.2026.09.010',
    '10.1056/NEJMoa2119115', '10.1056/NEJMoa1903307', '10.1056/NEJMoa1903835',
    '10.1016/S0140-6736(22)00367-1', '10.19401/j.cnki.1007-3639.2022.12.013',
    '10.1097/JU.0000000000003594', 'NCT02799602', 'NCT02489318', 'NCT01957436', 'NCT02446405'])
catalogues={
 'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
 'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv'}
p=argparse.ArgumentParser(); p.add_argument('--cache-dir',type=Path)
a=p.parse_args()
def check(item):
    name,url=item
    try:
        if a.cache_dir:
            b=(a.cache_dir/name).read_bytes()
        else:
            with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0 public evidence audit'}),timeout=18) as h:
                b=h.read()
        s=b.decode('utf-8-sig')
        return name,{'url':url,'snapshot':'2026-12-19 UTC archived public bytes' if a.cache_dir else 'live',
         'sha256':hashlib.sha256(b).hexdigest(),'rows':sum(1 for _ in csv.DictReader(io.StringIO(s))),
         'exact_counts':{i:s.casefold().count(i) for i in identifiers}}
    except Exception as e:
        return name,{'url':url,'status':'unavailable','reason':str(e)}
with ThreadPoolExecutor(max_workers=3) as w:
    inventory=dict(w.map(check,catalogues.items()))
print(json.dumps({'search_date':'2026-12-20 UTC','inventories':inventory,
 'pubpeer_links':['https://pubpeer.com/search?q='+quote(i,safe='') for i in identifiers],
 'web_index_queries':[
 '"10.3760/cma.j.cn112152-20250212-00053" "82.4%" "73.5%" 勘误 PubPeer',
 '"NEJMoa2119115" "82.4%" "73.5%" ARASENS TITAN academic audit PubPeer',
 '"5.7年" "4.7年" "0.54" "PEACE-1" 2026 中国癌症杂志 三联 更正',
 '"10.1056/NEJMoa2119115" erratum 1305 1306',
 '"S0140-6736(22)00367-1" correction PubPeer',
 '"10.6%" 恩扎卢胺 ENZAMET 外周感觉 神经病变 2025 指南'],
 'related_prior':[
 {'doi':'10.19401/j.cnki.1007-3639.2022.12.013','scope':'Chinese CPCC guideline already correctly reports docetaxel subgroup PEACE-1 rPFS HR 0.50 and OS HR 0.75 and describes the no-head-to-head comparison to NHT+ADT at that time.'},
 {'doi':'10.21037/tau-24-96','url':'https://tau.amegroups.org/article/view/122910/html','scope':'Chinese-led real-world publication publicly reports the ARASENS visceral interval 0.55–1.14; the interval itself is a control, not novel.'},
 {'doi':'10.1056/NEJMc2205310','scope':'NEJM correspondence, not used as a correction of the numerical attribution. The 2019 non-metastatic ARAMIS corrections are outside scope.'},
 {'tree':'4b2f0a6b10adb4b6ecde36d13d70462fc8b6435be2834fed5aefd6c5c23ebe1d','paths':4561,'truncated':False,'scope':'Read reports/round-42/stampede-prostate-guidance-provenance/README.md and reports/round-69/localized-prostate-monitoring/report-zh.md. R42 overlaps the CACA 2026 document only; its fields are STAMPEDE, CHAARTED, LATITUDE, and PSA units. R69 concerns localized active surveillance and PIVOT/ProtecT; R23/R24/R32/R54 target imaging, specimen, or diagnosis.'}],
 'bound':'Identifier searches sample bounded inventories. Original treatment results, trial design, already disclosed caveats and absolute rates are primary-source controls, and do not amount to either a claim of exhaustive knowledge or a finding about intent.'},ensure_ascii=False,indent=2))
