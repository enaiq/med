#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.1002/cncr.34761","10.1002/cncr.34344","10.1136/gut.2004.046631","10.1093/jnci/85.18.1483","10.1093/jnci/85.18.1492","10.1093/jnci/djp037","10.1111/1759-7714.13058","10.3971/j.issn.1000-8578.2022.21.1033")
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
  '"10.1002/cncr.34761" 743 763 783 1.21 .79 1.43 error correction',
  '"10.1002/cncr.34761" "72.6" "13.5" "3.5" Dawsey erratum',
  '"10.1002/cncr.34761" "7 years" "6 years" dysplasia correction',
  '"10.1093/jnci/djp037" .47 .047 erratum',
  'DOI-limited PubPeer, Blacklight and Metascience Observatory searches'
 ],
 'manual_observation':'The 2009 Linxian main-trial follow-up has a known correction (PMC2911040: Abstract P .47 to .047) and is used as a positive control, not a new finding. The 2019 and 2020 Chinese consensus statements reproduce the correct 2005 13.5-year pathology estimates. No prior indexed audit specifically matching the 2023 table cells and its graft of three 1994 estimates onto the 13.5-year horizon was identified in the stated public index scope.'
},ensure_ascii=False,indent=2))
