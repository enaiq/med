#!/usr/bin/env python3
"""Report exact identifiers searched in dated forensic catalogues and the repository path index."""
import argparse,csv,hashlib,io,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
KEYS=sorted(x.casefold() for x in [
 '10.3760/cma.j.cn112152-20251027-00530','10.1002/cai2.70062',
 '10.1016/j.annonc.2020.10.471','10.1158/1078-0432.CCR-24-2806','10.1200/JCO.2019.37.15_suppl.506',
 '10.1056/NEJMoa2105215','10.1016/j.annonc.2022.09.159','10.1016/j.annonc.2026.08.002',
 'NCT02789332','NCT02032823'])
A={
 'blacklight.csv':'https://blacklight.science/posts/papers-report-rng-data/data/seeded_in_paper.csv',
 'msorng.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-rng/csv',
 'msosupp.csv':'https://metascienceobservatory.org/scaling-forensic-metascience/findings/projects/europepmc-supplementary-files-scan/csv'}
P=argparse.ArgumentParser()
P.add_argument('--cache-dir', type=Path)
P.add_argument('--tree-file', type=Path)
args=P.parse_args()
def examine(kv):
    k,u=kv
    try:
      if args.cache_dir:
        b=(args.cache_dir/k).read_bytes()
      else:
        with urlopen(Request(u,headers={'User-Agent':'Mozilla/5.0 reproducible source check'}),timeout=15) as h: b=h.read()
      raw=b.decode('utf-8-sig')
      return k,{'url':u,'snapshot':'2026-12-19 UTC frozen public export' if args.cache_dir else 'live',
        'rows':sum(1 for _ in csv.DictReader(io.StringIO(raw))),
        'sha256':hashlib.sha256(b).hexdigest(),'exact_counts':{n:raw.casefold().count(n) for n in KEYS}}
    except Exception as x:
      return k,{'url':u,'status':'unavailable','reason':str(x)}
with ThreadPoolExecutor(max_workers=3) as p:out=dict(p.map(examine,A.items()))
terms=['olympia','geparola','breast-parp-trial-lineage','cai2.70062','20251027-00530','nct02032823','nct02789332','ccr-24-2806']
r={'date':'2026-12-20 UTC','catalogues':out,
   'query_string_log':[
     'site:pubpeer.com "10.3760/cma.j.cn112152-20251027-00530" OR "10.1002/cai2.70062" OR "10.1016/j.annonc.2020.10.471" OR "10.1056/NEJMoa2105215"',
     '"10.1016/j.annonc.2020.10.471" correction erratum cN-positive Table 2 GeparOLA PubPeer OR Blacklight OR 16',
     '"10.3760/cma.j.cn112152-20251027-00530" GeparOLA 更正 勘误 非劣效 15% PubPeer',
     '"10.1002/cai2.70062" correction non-inferiority GeparOLA OR PubPeer OR retraction'],
   'pubpeer_checks':['https://pubpeer.com/search?q='+quote(k,safe='') for k in KEYS],
   'index_scope':'Indexed domain searches yielded no exact discussion for the listed fields. The direct PubPeer searches for the Chinese original, English translation and GeparOLA could not be retrieved through the public reader. This does not certify that annotations do not exist.',
   'known_prior_art':[
     {'doi':'10.1016/j.annonc.2020.10.471','scope':'Original authors already disclosed that the prespecified one-arm pCR condition was not met and indicated that subgroup and arm comparisons were exploratory. A Journal Pre-proof public archive has Table 2 cN positive comparator 16. The new contribution is the bilingual 15% premise and reported significance mapped to the exact table and independent arithmetic.'},
     {'doi':'10.1158/1078-0432.CCR-24-2806','scope':'Original authors already disclosed the four-year results and the t/gBRCA-unmutated subgroup. The exact results are used as a source distinction, not described as a new clinical outcome.'},
     {'doi':'10.1056/NEJMoa2105215','scope':'First NEJM report published the at-least-2-cm wording; the registered protocol uses greater than 2 cm and published later text agrees with the protocol. The new audit shows the version difference and mistranslation of the grouping logic.'},
     {'doi':'10.1016/j.annonc.2022.09.159','scope':'Original OlympiA IA2 reports four-year rates (olaparib versus placebo). The new finding is their specific comparator wording and paragraph placement in the authorized derivative.'}],
   'repository':{'tree':'aa52946f9b7be1051077c4d110bf6af7ed443c2bb1a46023e50f306b8c702fad','entries':4822,'truncated':False,
    'keys':terms,
    'sources_directly_read':[
      'reports/round-100/ovarian-first-line-parp/report-zh.md',
      'reports/round-82/brca-risk-reducing-surgery/report-zh.md',
      'reports/round-47/breast-cdk46-table-timepoint-eligibility/README.md'],
    'distinction':'Ovarian maintenance trials (SOLO1, PAOLA-1, PRIME and others), BRCA risk reducing surgery, and breast CDK4/6 trials address different interventions and cohorts.'}}
if args.tree_file:
 tr=json.loads(args.tree_file.read_text())
 assert tr['sha']==r['repository']['tree'] and len(tr['tree'])==r['repository']['entries'] and not tr['truncated']
 r['repository']['exact_path_counts']=[sum(k in v['path'].casefold() for v in tr['tree']) for k in terms]
print(json.dumps(r,ensure_ascii=False,indent=2))
