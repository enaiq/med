#!/usr/bin/env python3
"""Bounded public forensic inventories, exact case-folded DOI or trial IDs."""
import argparse, csv, hashlib, io, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
identifiers=sorted(s.casefold() for s in [
 '10.19538/j.fk2022010115','10.13283/j.cnki.xdfckjz.2025.02.001','10.1200/JCO.22.01549',
 '10.1016/j.ygyno.2020.10.005','10.1001/jamaoncol.2023.2283','10.1016/S0090-8258(22)01298-7',
 '10.3389/fonc.2024.1336616','10.1371/journal.pone.0294647','10.1056/NEJMoa1909707',
 '10.1056/NEJMoa1911361','10.1016/j.annonc.2024.08.2241','NCT03709316','NCT01844986','NCT02477644','NCT02655016','NCT02470585'])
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
 '"10.19538/j.fk2022010115" "PAOLA-1" 勘误 OR 更正 OR PubPeer 25',
 '"10.13283/j.cnki.xdfckjz.2025.02.001" "复发或死亡" 勘误 OR 更正 OR PubPeer',
 '"10.3389/fonc.2024.1336616" "19.2-NE" correction OR PubPeer OR corrigendum',
 '"10.1371/journal.pone.0294647" VELIA "HRD without" correction OR PubPeer OR prior audit 0.80',
 '"10.1056/NEJMoa1909707" "0.74" reported subgroup correction ASCO',
 '"10.1200/JCO.22.01549" SOLO1 0.0004 0.0001 commentary'],
 'related_prior':[
  {'doi':'10.1371/journal.pone.0317158','scope':'Formal January 2025 PLOS ONE funding-only correction.'},
  {'doi':'10.1200/JCO.19.02960','scope':'The ASCO guideline already reports the narrower VELIA subgroup HR 0.74 [0.52,1.06]. The original contribution is the formula-level reconstruction of the later PLOS Figure 2E row from the broader interval and sensitivity replacement.'},
  {'doi':'10.1200/JCO.22.01549','scope':'The article itself, also discussed in the literature, gives the stringent interim significance boundary. The contribution here is the exact domestic endpoint-label assignment in its 2025 primary PDF.'},
  {'tree':'84af739058183f88a8c8fbe16776259462e3afad712cd7643accefc14a5015fe','paths':4646,'truncated':False,'scope':'R25 NORA is recurrent platinum-sensitive maintenance; R52 ovarian HIPEC is intraoperative; R85 recurrent second cytoreduction. All three reports were read for evidence scope. This case uses first-line SOLO1, PAOLA-1, PRIME, PRIMA and VELIA and their specific references.'}],
 'bound':'The dated catalogues and web searches are bounded. The registrations, primary biomarker definitions, already-public changes, and correction are controls, rather than claimed discoveries.'},ensure_ascii=False,indent=2))
