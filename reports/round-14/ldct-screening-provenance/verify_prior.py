#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.3779/j.issn.1009-3419.2025.102.43","10.3779/j.issn.1009-3419.2023.102.10","10.3760/cma.j.cn112152-20240828-00373","10.3760/cma.j.cn112152-20241223-00583","10.1093/jnci/dju284","10.1093/annonc/mdz117","10.1093/annonc/mdz169")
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
  'checked_utc': datetime.now(timezone.utc).isoformat(),
  'catalogues_and_publisher_DOI_metadata':data,
  'manual_index_queries':[
    '"10.3779/j.issn.1009-3419.2025.102.43" correction erratum PubPeer',
    '"10.3779/j.issn.1009-3419.2023.102.10" correction erratum PubPeer MILD',
    '中国肺癌低剂量CT筛查指南 2025 起始 年龄 [21] 40 45 50 国家卫生健康委 勘误',
    '"36.8%" "3.0%" "肺癌" Gierada "1.5%" 指南 误引',
    '"10.1093/jnci/dju284" China 2025 guideline 1.5% 36.8% correction'
  ],
  'manual_index_observation': 'The January/December guideline texts, the primary papers, the official 2024 announcement and a 2025 comparison article (which accurately copied the underlying baseline 5/6 mm values) were found. The MILD June 2019 erratum addresses only the original Figure 1 caption. Searches did not turn up a matching public forensic report of the later mixed Table 2 cell pair or the other guideline-specific items. Unindexed discussions and nonpublic records remain outside coverage.'
},ensure_ascii=False,indent=2))
