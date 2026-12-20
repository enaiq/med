#!/usr/bin/env python3
"""Bounded public forensic inventories, exact case-folded DOI or trial IDs."""
import argparse, csv, hashlib, io, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
identifiers = sorted(s.casefold() for s in [
    '10.3969/j.issn.1674-8115.2026.05.012','10.1056/NEJMoa2302312',
    '10.1038/s41591-025-03566-1','10.1200/JCO.2017.72.5952',
    '10.1158/1078-0432.CCR-22-3915','10.1186/s12916-024-03564-z',
    '10.1016/S1470-2045(24)00334-6','10.19401/j.cnki.1007-3639.2023.10.008',
    'NCT03914612','NCT02054806','NCT02715284','NCT03603184','ChiCTR2000031932'])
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
 '"10.3969/j.issn.1674-8115.2026.05.012" 勘误 PubPeer',
 '"陈毓涵" "艾志宏" "13.1" "8.7" 子宫内膜癌 表2 更正',
 '"NEJMoa2302312" "12-month" correction NRG-GY018 PubPeer Academic Audit',
 '"10.1038/s41591-025-03566-1" "NRG-GY018" corrigendum',
 '"10.1200/JCO.2017.72.5952" "75" "23" PubPeer',
 '"10.1158/1078-0432.CCR-22-3915" "141" "143" PubPeer',
 '"10.1186/s12916-024-03564-z" "CAP 04" correction',
 '"13.1" "8.7" "0.44-0.74" "NRG-GY018" 子宫内膜癌'],
 'related_prior':[
 {'doi':'10.1038/s41591-025-03566-1','scope':'The authors already state the change from HR 0.54 to 0.57 after MMR reassignment and the corresponding two pMMR numbers. Novelty is the specific domestic attribution and matching fields, not the underlying published versions.'},
 {'doi':'10.19401/j.cnki.1007-3639.2023.10.008','scope':'An original Chinese consensus already gives 11.7 vs 8.7 months and HR 0.57, consistent with the original conference slide 14; treated as a positive control.'},
 {'tree':'46dc77cd021d0003633d158130eb6b50466b0ea9dbb4fa1aa62de2fbaf7b4880','paths':4600,'truncated':False,'scope':'Read reports/round-24/duo-e-endometrial-chain/report-zh.md and reports/round-86/endometrial-totem-surveillance/report-zh.md. The earlier DUO-E analysis in a shared guideline is separate. R27, R55 and R81 use tissue, public expression or MRI; not these trial-table fields.'}],
 'bound':'Identifier searches sample bounded inventories. Primary trial results, formally reported revisions and original subgroup definitions are prior public material. Index coverage does not prove absence of an earlier observation.'},ensure_ascii=False,indent=2))
