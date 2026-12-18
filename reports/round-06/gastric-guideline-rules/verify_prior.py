#!/usr/bin/env python3
"""Record public correction metadata and reproducible DOI lookups."""
from urllib.request import Request,urlopen
from urllib.parse import urlencode, quote
from datetime import datetime, timezone
import csv, io, json, hashlib, concurrent.futures
dois=['10.21147/j.issn.1000-9604.2022.03.04','10.21147/j.issn.1000-9604.2019.05.01','10.3978/j.issn.2224-4778.2011.12.03','10.3760/cma.j.cn115610-20220726-00432','10.21147/j.issn.1000-9604.2022.05.04']
catalogs={
 'blacklight':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'observatory_copy':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv',
 'observatory_rng':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
 'handmer':'https://science.caseyhandmer.com/alzheimers/',
 'checks':'https://api.evidence.guide/checks/v1/public/identifier-counts?'+urlencode([('id','doi:'+d) for d in ['10.3389/fpls.2023.932923']+dois]),
 'europepmc_article_record':'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A35873885&resultType=core&format=json',
 **{d:'https://api.crossref.org/works/'+quote(d,safe='') for d in dois}
}
def read(t):
 k,u=t
 try:
  with urlopen(Request(u,headers={'User-Agent':'medical-literature-evidence-check/1.0'}),timeout=15) as r:b=r.read()
  v={'url':u,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
  s=b.decode('utf-8-sig')
  if k in dois:
   j=json.loads(s)['message'];v.update(title=j.get('title'),relations=j.get('relation'),update_to=j.get('update-to'),updated_by=j.get('updated-by'))
  elif k=='europepmc_article_record':
   j=json.loads(s)['resultList']['result'][0];v.update(source_title=j['title'],comment_correction_list=j.get('commentCorrectionList'))
  elif k=='checks':v['ordered_payload']={'doi_order':['10.3389/fpls.2023.932923']+dois,'reply':json.loads(s)}
  else:
   v['doi_counts']={d:s.lower().count(d.lower()) for d in dois}
   if u.endswith('csv') or u.endswith('/csv'): v['csv_data_rows']=len(list(csv.DictReader(io.StringIO(s))))
  return k,v
 except Exception as e: return k,{'url':u,'error':str(e),'coverage':'unknown'}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:data=dict(pool.map(read,catalogs.items()))
print(json.dumps({'utc_checked':datetime.now(timezone.utc).isoformat(),'direct_DOI_and_metadata':data,
  'targeted_web_search_queries':['10.21147/j.issn.1000-9604.2022.03.04 pepsinogen erratum', 'decreases up to 50 gastric cancer partial response WHO Chinese', 'or PG I/PG II ≤3.0 gastric cancer Chinese guidelines erratum','site:pubpeer.com 10.21147/j.issn.1000-9604.2022.03.04 gastric guidelines pepsinogen','10.21147/j.issn.1000-9604.2022.03.04 correction 500 micrometers','10.3978/j.issn.2224-4778.2011.12.03 erratum'],
  'targeted_web_search_observation':'NHC source, three English editions and 2022 journal commentary were retrieved. The commentary interprets the 7→3 cutoff change; the targeted search returned original instances of the two English phrasings, not an explicit comparator correction. PubPeer community coverage was not established.'},ensure_ascii=False,indent=2))
