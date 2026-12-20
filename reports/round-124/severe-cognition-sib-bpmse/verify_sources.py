#!/usr/bin/env python3
"""Check offline transcription and source-locator consistency, not network."""
import hashlib
import json
from pathlib import Path
from urllib.parse import urlsplit
import sys

def read(name,i):
    if len(sys.argv)>1:
        return sys.argv[i].encode('utf8')
    return Path(__file__).with_name(name).read_bytes()
s=read('sources.json',1); d=read('inputs.json',2)
m,o=json.loads(s),json.loads(d)
index={x['id']:x for x in m['records']}
assert len(index)==len(m['records'])
for x in index.values():
    u=urlsplit(x['url'])
    assert u.scheme=='https' and u.netloc and x['loc']
    assert all(f not in u.path.lower() for f in ('viewfile','/download','/supplement','.pdf'))
p=o['Huang2020']; c=o['Fu2021']; h=o['Hou2019']; l=o['domestic_evidence_chain']
for label in (p['source'],c['source'],h['source'],l['review'],l['validation_reference']):
    assert label in index
assert p['n_less_severe']+p['n_more_severe']==100
assert p['tables']['partitions']['Table 4 CDR'][0][0]==p['n_less_severe']
assert p['tables']['partitions']['Table 4 CDR'][1][0]==p['n_more_severe']
assert sum(c['n'])==102 and sum(c['subscale_caps'])==25
assert sum(h['group_n'])==h['n']
assert all([g[0] for g in x['groups']]==h['group_n'] for x in h['raw_table2'])
print(json.dumps(dict(scope='offline transcription and source-locator consistency only',
          source_count=len(index),source_ids=list(index),date_checked=m['date_checked'],
          sources_sha256=hashlib.sha256(s).hexdigest(),inputs_sha256=hashlib.sha256(d).hexdigest()),ensure_ascii=False,indent=2))
