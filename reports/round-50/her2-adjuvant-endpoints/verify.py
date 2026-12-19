#!/usr/bin/env python3
from argparse import ArgumentParser
from decimal import Decimal
from hashlib import sha256
from json import dumps, loads
from pathlib import Path
import re
from xml.etree import ElementTree as ET
p=ArgumentParser(); p.add_argument('--jats',type=Path); a=p.parse_args()
e=loads(Path(__file__).with_name('evidence.json').read_text(),parse_float=Decimal)
c,k,ap,db=(e[z] for z in ('consensus','KATHERINE','APHINITY','DB05'))
complement=[100-x for x in [k['idfs_7yr_tdm1_pct'],ap['idfs_8yr_pertuzumab_itt_pct'],ap['idfs_8yr_pertuzumab_npct']]]
assert complement==c['recurrence_stated_percent']
if a.jats:
    raw=a.jats.read_bytes()
    assert sha256(raw).hexdigest()==c['sha256']
    root=ET.fromstring(raw)
    paras=[' '.join(''.join(k.itertext()).split()) for k in root.findall('.//body//p')]
    assert any(all(s in z for s in ['88.4%', '11.6%', '13.9%','19.2%','recurrence within 7 years']) for z in paras)
    assert any(re.search(r'subgroup analysis.{0,400}0\.64', z, flags=re.I) for z in paras)
assert db['bmfi_hr_ci'][1]<1<db['bmfi_hr_ci'][2]
assert db['idfs_hr_ci'][2]<1
def rr(events, n):
    return [float(round(Decimal(x)*100/y,4)) for x,y in zip(events,n)]
print(dumps({
  'complements_matches_consensus_statements':list(map(float,complement)),
  'DB05_ITT_CNS_crude_percent_not_KM_or_HR':rr(db['cns_events_for_bmfi'],db['randomized']),
  'DB05_BMFI_point_relative_hazard_difference_percent':float((1-db['bmfi_hr_ci'][0])*100),
  'DB05_iDFS_3yr_difference_pp':float(db['idfs_3yr_pct'][0]-db['idfs_3yr_pct'][1]),
},indent=2))
