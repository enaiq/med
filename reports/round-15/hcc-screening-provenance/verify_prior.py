#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=("10.12290/xhyxzz.2026-0487","10.3760/cma.j.cn115610-20260409-00187","10.12015/issn.1674-8034.2026.08.001","10.12290/xhyxzz.2024-0304","10.1016/j.eclinm.2024.102718","10.1055/s-0042-119529","10.1016/j.cgh.2019.11.012","10.1038/s43018-023-00618-8","10.1002/hep.30233")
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
 'specific_public_queries':[
  '"10.1016/j.eclinm.2024.102718" correction corrigendum ALARM 0.944 0.955 Table 2 PubPeer',
  '"ALARM" "0.944" "30/31" "0.955" liver prediction oversampling confidence intervals',
  '2026 原发性肝癌诊疗指南 85.6 93.3 PIVKA 病死率 勘误 引文',
  '"10.12015/issn.1674-8034.2026.08.001" GALAD 85.6 93.3 2026 correction PubPeer',
  '"s43018-023-00648-2" correction Zeng Hongmei original Incorrect sentence table data'
 ],
 'known_other_publications':{
  'https://doi.org/10.1038/s43018-023-00648-2':'Correction covered the order of the last two authors.',
  'https://doi.org/10.14218/JCTH.2022.00013':'Table 3 separately lists full and early GALAD results for the two Best studies.',
  'https://doi.org/10.1002/14651858.CD002799.pub2':'Previously investigated Shanghai randomized screening trial publication differences are outside this case.'
 },
 'manual_index_observation':'The indexed material examined included these existing findings and the original cases; it did not yield a matched report of the six ALARM count-conditioned confidence interval discrepancies or the 2026 guideline-specific citation transfers. Unindexed conversations and closed records remain outside coverage.'
},ensure_ascii=False,indent=2))
