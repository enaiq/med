#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.1016/j.jncc.2024.06.005','10.1016/S2214-109X(18)30127-X','10.21147/j.issn.1000-9604.2025.06.04','10.1016/j.mmr.2026.100045','10.1016/S2214-109X(18)30113-X')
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
  with urlopen(Request(u,headers={'User-Agent':'survival-statistics-audit/1.0'}),timeout=15) as r:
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
  '"10.1016/j.jncc.2024.06.005" "34,845" "34,854" 977 correction Erratum PubPeer',
  '"10.21147/j.issn.1000-9604.2025.06.04" "30113-X" citation correction PubPeer 47.7',
  '"10.1016/j.mmr.2026.100045" population life table supplementary correction 0.002408 PubPeer',
  '相对生存率 92.9 健康时报 2024 勘误 原始 生存率',
  '"43.7%" "2019–2021" "among patients diagnosed" cancer survival China 2026'],
 'manual_index_observation':'The relative-vs-observed distinction and the period/hybrid approach are published concepts; the source article already discloses its hybrid estimator and updated weights. Search results examined gave the papers, legitimate summary and the news item, without a matching correction or specific independent forensic report. Unindexed PubPeer and closed material are outside assured coverage.'},
 ensure_ascii=False,indent=2))
