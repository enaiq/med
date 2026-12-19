#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3971/j.issn.1000-8578.2025.25.0616","10.1038/s41591-024-03153-w","10.1053/j.gastro.2024.12.033","10.1186/s12876-025-03886-z","10.11735/j.issn.1004-0242.2022.07.A002","10.1136/bmj.l5016","10.1053/j.gastro.2022.03.039")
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
  '"10.3971/j.issn.1000-8578.2025.25.0616" Pan 47601 46474 勘误',
  '"10.1038/s41591-024-03153-w" erratum correction 180284 Linqu 25–45 35 43',
  '"10.1053/j.gastro.2024.12.033" 50305 25576 24729 erratum',
  '"10.1186/s12876-025-03886-z" 47601 47647 Pan correction',
  'DOI-limited queries covering PubPeer, Blacklight and Metascience Observatory'
 ],
 'manual_observation':'The 2025 Ford original explicitly published the effective-size correction, and the Chinese article labels effective size in its table note. These are prior reports of the adjustment itself. No indexed specific correction or independent audit of the displayed Chinese parentheses and the different Wu complete-sample count was identified within the listed scope.'
},ensure_ascii=False,indent=2))
