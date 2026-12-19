#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.19401/j.cnki.1007-3639.2021.06.06','10.3969/j.issn.1006-7795.2021.06.020','10.21147/j.issn.1000-9604.2022.03.06','10.3760/cma.j.cn113030-20250425-00160','10.1002/ijgo.12969')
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
 '10.19401/j.cnki.1007-3639.2021.06.06 子宫颈癌 表2 T1b2 T1b3 勘误 PubPeer',
 '10.3969/j.issn.1006-7795.2021.06.020 53/65 154/167 15.72 勘误 PubPeer',
 '10.21147/j.issn.1000-9604.2022.03.06 3 mm IA1 IB2 correction PubPeer',
 '10.3760/cma.j.cn113030-20250425-00160 宫颈癌 放疗 附录 分期 等号 勘误',
 'FIGO 2019 Cervix Box 1 Corrigendum 10.1002/ijgo.12969'],
 'manual_index_observation':'The FIGO source-table corrigendum and Olthof et al. 2020 (10.1136/ijgc-2020-001959) are already published and explicitly precede this audit. Olthof et al. identifies two distinct Salvo reviews, not the three Chinese guidance editions or the Liu study audited here. The selected CACA and radiation articles return the original documents and reproductions; the respective table layouts and downstream versions are the newly checked scope. Search on the Liu reference yielded original issue/article records. No inspected hit independently described the four paper-specific findings as a case. Not a claim about private discussions or exhaustive PubPeer coverage.'},
 ensure_ascii=False,indent=2))
