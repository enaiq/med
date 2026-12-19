#!/usr/bin/env python3
"""Check DOI-linked correction records and public audit catalogue presence."""
from urllib.request import Request,urlopen
from urllib.parse import quote,urlencode
from datetime import datetime,timezone
import csv,io,json,hashlib,concurrent.futures
dois=('10.21037/tcr-24-1455','10.1200/JCO.2011.38.2697','10.12290/xhyxzz.2026-0487','10.12290/xhyxzz.2024-0304','10.1159/000530495','10.3760/cma.j.cn112152-20201109-00970','10.16781/j.CN31-2187/R.20220648')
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
  '10.21037/tcr-24-1455 97.4 13.7 Youden wrong PubPeer correction',
  '10.1200/JCO.2011.38.2697 AFP <400 77.7 84.5 86.1 76.8 BCLC 0 guideline comparison correction',
  '原发性肝癌诊疗指南 86.1 76.8 BCLC 0 勘误',
  '肝癌分层筛查 94.1 正确率 AUC miRNA 97 98 勘误',
  'National HCC guideline 10.12290/xhyxzz.2026-0487 7 miRNA PubPeer correction'],
 'manual_index_observation':'TCR has a public peer review file; reviewer A6 reads the printed HPV+ploidy combination as best on Youden, without identifying the numeric conflict. A1, A2, A5 and A8 are credited for prior criticism of the low TCT sensitivity, threshold wording, selection and assay class. For miRNA, the 2020 screening document correctly names stage 0 in its [97] citation, the 2020 laboratory consensus preserves the <400 comparator, and a 2024 vendor article correctly distinguishes stage 0; these are prior positive controls. Search of the named version/year/metric combinations returned the original documents and secondary repetitions, without a matching prior version-chain audit in the inspected public results. Direct PubPeer coverage is not established.'},
 ensure_ascii=False,indent=2))
