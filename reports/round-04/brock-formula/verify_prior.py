#!/usr/bin/env python3
"""Record public correction metadata and reproducible DOI lookups."""
from urllib.request import Request,urlopen
from urllib.parse import urlencode
from datetime import datetime, timezone
import csv, io, json, hashlib, concurrent.futures
dois=['10.3779/j.issn.1009-3419.2021.102.29','10.3971/j.issn.1000-8578.2023.22.1209','10.1016/j.crad.2024.106788']
catalogs={
 'blacklight':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'observatory_copy':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
 'observatory_rng':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
 'handmer':'https://science.caseyhandmer.com/alzheimers/',
 'checks':'https://api.evidence.guide/checks/v1/public/identifier-counts?'+urlencode([('id','doi:'+d) for d in ['10.3389/fpls.2023.932923']+dois]),
 **{d:'https://api.crossref.org/works/'+d for d in dois}
}
def read(t):
 k,u=t
 try:
  with urlopen(Request(u,headers={'User-Agent':'medical-literature-evidence-check/1.0'}),timeout=15) as r:b=r.read()
  v={'url':u,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
  s=b.decode('utf-8-sig')
  if k in dois:
   j=json.loads(s)['message'];v.update(title=j.get('title'),relations=j.get('relation'),update_to=j.get('update-to'),updated_by=j.get('updated-by'))
  elif k=='checks':v['ordered_payload']={'doi_order':['10.3389/fpls.2023.932923']+dois,'reply':json.loads(s)}
  else:
   v['doi_counts']={d:s.lower().count(d.lower()) for d in dois}
   if u.endswith('csv') or u.endswith('/csv'): v['csv_data_rows']=len(list(csv.DictReader(io.StringIO(s))))
  return k,v
 except Exception as e: return k,{'url':u,'error':str(e),'coverage':'unknown'}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:data=dict(pool.map(read,catalogs.items()))
print(json.dumps({'utc_checked':datetime.now(timezone.utc).isoformat(),'direct_DOI_and_metadata':data,
  'targeted_web_search_queries':['Brock 5.3854 肿瘤防治研究 引用 直径 勘误','Liu 1209 Brock 模型 公式 直径 错误','王昭珏 Brock 5.5537 勘误 肺结节'],
  'targeted_web_search_observation':'Original papers, original model and correct Chinese implementation were retrieved. No previously published issue specific to the two articles and this formula was retrieved in the inspected results. This is not an exhaustive PubPeer read.'},ensure_ascii=False,indent=2))
