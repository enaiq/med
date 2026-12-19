#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.13201/j.issn.2096-7993.2025.09.007","10.12290/xhyxzz.2025-0791","10.3760/cma.j.cn112139-20260714-00313","10.1177/10507256251363120","10.1089/thy.2023.0076")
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
print(json.dumps({'checked_utc':datetime.now(timezone.utc).isoformat(),
'catalogues_and_publisher_DOI_metadata':data,
'manual_index_queries':[
 '"10.13201/j.issn.2096-7993.2025.09.007" correction PubPeer 甲状腺 进展',
 '"0.051" "0.017" "尤鲜" "甲状腺" 进展 Cox 勘误',
 '"10.1089/thy.2023.0076" "2450" "2452" erratum correction PubPeer',
 '"10.12290/xhyxzz.2025-0791" 宫内 0.009 统计差异 勘误',
 '"10507256251363120" 00313 "推荐意见14" 且 患者 原文 修订'
],
'observation':'Search hits examined included the original articles, the uncorrected text-versus-Table 3 counts, and independent original clinical interpretations. No matching indexed notice fixing these particular values or the translated recommendation was located in this snapshot. Catalogues have finite public coverage.'
},ensure_ascii=False,indent=2))
