#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.13390/j.issn.1672-1861.2023.04.029","10.1016/j.gocm.2023.10.005","10.1016/j.jasc.2023.03.008","10.1002/cam4.1060","10.1001/jamaoncol.2020.6575","10.1016/S0140-6736(19)32356-6")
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
print(json.dumps({
 'checked_utc':datetime.now(timezone.utc).isoformat(),
 'catalogues_and_publisher_DOI_metadata':data,
 'manual_queries':[
  '"10.1016/j.gocm.2023.10.005" "93%" all screenings HPV correction',
  '"10.13390/j.issn.1672-1861.2023.04.029" "93%" HPV 筛查 勘误',
  '"10.1002/cam4.1060" 132 85 140 cotesting denominator correction PubPeer',
  '"10.1001/jamaoncol.2020.6575" "0.04" "0.02" Table 2 CIN3 5 8 correction',
  '"ChiCTR1900022530" "erratum" "CIN3+" JAMA cervical 18176'
 ],
 'manual_observation':'The original articles and guideline transcriptions were identifiable, including the distinct crude, weighted and imputation analyses. A matching indexed correction or third-party finding for the three specific cross-references and rate cells was not identified. The finite public catalogue coverage is recorded here.'
},ensure_ascii=False,indent=2))
