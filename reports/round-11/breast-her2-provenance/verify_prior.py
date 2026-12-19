#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.21147/j.issn.1000-9604.2022.03.02','10.1038/s41598-019-53003-w','10.1186/s13058-024-01884-9','10.3760/cma.j.issn.0529-5807.2019.03.001','10.3760/cma.j.cn112151-20241009-00664')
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
  '"10.1186/s13058-024-01884-9" "Fig. 4" U11 P14 correction PubPeer',
  '"10.1038/s41598-019-53003-w" group 3 "Table 3" correction PubPeer',
  '"10.21147/j.issn.1000-9604.2022.03.02" HER2 >6 >2.0 appendix correction',
  '中国 乳腺癌 诊疗指南 2022 HER2 基因 >6 比值 >2.0 附件6 更正',
  '10.1186/s13058-024-01884-9 10.1038/s41598-019-53003-w PubPeer correction'],
 'manual_index_observation':'Inspected results contained the source papers and professional rule editions. The 2019 and 2024 diagnostic rule differences are already publicly discussed and treated as context. In the inspected hits no notice or critique matched the audit of the particular 2022 document excerpts, the Wang table versus body comparison, or the Xue 14-versus-16 panel. Restricted or unindexed PubPeer coverage remains unverified.'},
 ensure_ascii=False,indent=2))
