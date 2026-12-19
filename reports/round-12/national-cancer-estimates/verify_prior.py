#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.3760/cma.j.cn112152-20240119-00035','10.1016/j.jncc.2024.01.006','10.3760/cma.j.cn112152-20260205-00079','10.3760/cma.j.cn112152-20240208-00068','10.12354/j.issn.1000-8179.2026.20251207','10.5306/wjco.v16.i6.107016','10.3322/caac.21834')
positive='10.3389/fpls.2023.932923'
catalogues={
 'blacklight':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'observatory_copy':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
 'observatory_rng':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
 'handmer':'https://science.caseyhandmer.com/alzheimers/',
 'evidence_guide':'https://api.evidence.guide/checks/v1/public/identifier-counts?'+urlencode([('id','doi:'+k) for k in (positive,)+dois]),
 **{k:'https://api.crossref.org/works/'+quote(k,safe='') for k in dois},
}
def read(k,u):
 try:
  with urlopen(Request(u,headers={'User-Agent':'cancer-study-audit/1.0'}),timeout=15) as r:
   b=r.read()
  x={'url':u,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
  s=b.decode('utf-8-sig')
  if k in dois:
   m=json.loads(s)['message'];x.update(title=m.get('title'),relation=m.get('relation'),updated_by=m.get('updated-by'),update_to=m.get('update-to'))
  elif k=='evidence_guide':
   x.update(doi_order=(positive,)+dois,reply=json.loads(s))
  else:
   x['doi_counts']={d:s.lower().count(d.lower()) for d in dois}
   if u.endswith('csv'):x['csv_data_rows']=len(list(csv.DictReader(io.StringIO(s))))
  return k,x
 except Exception as e:
  return k,{'url':u,'status':'unavailable','error':str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
 data=dict(pool.map(lambda k:read(k,catalogues[k]),catalogues))
print(json.dumps({'checked_utc':datetime.now(timezone.utc).isoformat(),'catalogues_and_publisher_DOI_metadata':data,
 'manual_index_queries':[
  '"10.3760/cma.j.cn112152-20240119-00035" "257.42" "257.40" 勘误 胃癌 35.87 乳腺 35.72',
  '"10.3760/cma.j.cn112152-20240208-00068" PubPeer 勘误 "top three" China US',
  '"10.12354/j.issn.1000-8179.2026.20251207" 勘误 260.8 1738.02',
  '"10.5306/wjco.v16.i6.107016" correction "46.61%" PubPeer',
  '全国 癌症 257.42 140.06 117.34 肿瘤 死亡 勘误',
  'GLOBOCAN 2022 新发 1738.02 966.73 邹小农 勘误'],
 'manual_index_observation':'The correct stomach-versus-female-breast ranking is already reported in the companion JNCC paper, IARC China factsheet and some downstream publications. This audit credits those records and independently documents the different label in the Chinese-source abstract, the government-hosted enterprise slide, and the specified paper-specific comparisons. No matching correction or forensic report appeared in the inspected search results. PubPeer and unindexed or restricted material remain outside assured coverage.'},
 ensure_ascii=False,indent=2))
