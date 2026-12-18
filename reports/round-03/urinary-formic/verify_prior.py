#!/usr/bin/env python3
"""Refresh public identifier checks; network/parse failures stay unknown."""
import concurrent.futures as cf, csv, hashlib, io, json, re
from urllib.parse import urlencode,quote
from urllib.request import Request,urlopen
from datetime import datetime, timezone
DOIS=['10.3389/fnagi.2022.1046066','10.3389/fnagi.2022.820385','10.1136/gpsych-2023-101310','10.1136/gpsych-2024-102020','10.3760/cma.j.cn115354-20230330-00191']
urows=[('blacklight','https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv'),('handmer','https://science.caseyhandmer.com/alzheimers/'),('observatory','https://metascienceobservatory.org/scaling-forensic-metascience/findings')]
for d in DOIS:
    urows += [('checks:'+d,'https://api.evidence.guide/checks/v1/public/identifier-checks?'+urlencode({'scheme':'doi','value':d})),('crossref:'+d,'https://api.crossref.org/works/'+quote(d,safe='/'))]
def one(t):
 k,u=t
 try:
  with urlopen(Request(u,headers={'User-Agent':'medical-literature-evidence-check/1.0'}),timeout=16) as r: raw=r.read()
  b=raw.decode('utf-8-sig'); row={'url':u,'status':'read','bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}
  if k.startswith('checks:'):
   j=json.loads(b); typ=[(f,len(j[f])) for f in ['items','checks','publications','records','results','approved_checks'] if isinstance(j.get(f),list)]
   row.update(listed_counts=typ, total_count=j.get('total_count'), schema_version=j.get('schema_version'),top_level_keys=list(j.keys()))
  elif k.startswith('crossref:'):
   j=json.loads(b)['message']; row.update(title=j.get('title'),relations=j.get('relation',{}),update_to=j.get('update-to',[]),updated_by=j.get('updated-by',[]))
  else:
   row['doi_string_occurrences']={d:b.lower().count(d.lower()) for d in DOIS}
   if k=='blacklight': row['rows_excluding_header']=len(list(csv.DictReader(io.StringIO(b))))
  return k,row
 except Exception as e: return k,{'url':u,'status':'unknown','error':type(e).__name__+' '+str(e)}
with cf.ThreadPoolExecutor(9) as pool: results=dict(pool.map(one,urows))
print(json.dumps({'checked_at_utc':datetime.now(timezone.utc).isoformat(),'scope':'Direct identifier checks, raw string matches and Crossref work records; absent links do not exhaust related notices, preprints, clinical guidelines or post-publication discussion.','sources':results},ensure_ascii=False,indent=2))
