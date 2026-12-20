#!/usr/bin/env python3
"""Check the offline transcription bundle; no URLs are fetched."""
import hashlib
import json
import sys
from pathlib import Path
from urllib.parse import urlsplit

def read(name, idx):
    if len(sys.argv)>1:
        return sys.argv[idx].encode('utf8')
    return Path(__file__).with_name(name).read_bytes()

manifest=read('sources.json',1)
inputs=read('inputs.json',2)
s,d=json.loads(manifest),json.loads(inputs)
rec={o['id']:o for o in s['records']}
assert len(rec)==len(s['records'])
for v in rec.values():
    u=urlsplit(v['url'])
    assert u.scheme=='https' and u.netloc and v['locator'] and v['role']
    assert not any(x in u.path.lower() for x in ('/viewfile/','/download/','/supplement/','.pdf'))
for key in d:
    assert d[key]['source'] in rec
li,y,h=d['Li2015'],d['Yu2025'],d['Huang2023']
assert li['outcomes'][3][:3]==['GDS',li['baseline_gds_mean'],'5.2']
assert len(li['spearman'])==3
assert len(h['table1'])==4 and len(h['table2'])==4
assert y['post_means_sd'][1]==['MoCA','16.16','2.68','11.52','2.67']
assert y['shared_reference_number']==5 and h['shared_reference_number']==1
assert h['followup_adl_months']==y['followup_adl_months']
print(json.dumps({
  'scope':'offline transcription / source-locator consistency only',
  'source_count':len(rec),
  'source_ids':list(rec),
  'analysis_source_ids':{key:d[key]['source'] for key in d},
  'checked_utc':s['checked_utc'],
  'inputs_sha256':hashlib.sha256(inputs).hexdigest(),
  'sources_sha256':hashlib.sha256(manifest).hexdigest()
},ensure_ascii=False,indent=2))
