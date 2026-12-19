#!/usr/bin/env python3
"""Rebuild the published training cohort aggregates; relies on main raw CEL provenance result."""
import argparse, collections, csv, gzip, json, hashlib
from pathlib import Path
from xml.etree import ElementTree as E
P=argparse.ArgumentParser(description=__doc__)
P.add_argument('--cache',type=Path,required=True)
P.add_argument('--main-results',type=Path,required=True)
a=P.parse_args()
files=['GSE12090','GSE15641','GSE19949-GPL3921','GSE8271-GPL4866','GSE7023','GSE19982']
order=['Normal','ccRCC','chRCC','pRCC','RO']
C={}
for k in files:
 m={}
 with gzip.open(a.cache/(k+'.matrix'),'rt') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith(('!Sample_title','!Sample_source_name_ch1')):
    h,*v=next(csv.reader([l],delimiter='\t')); m.setdefault(h,v)
 c=collections.Counter()
 for t,s in zip(m['!Sample_title'],m['!Sample_source_name_ch1']):
  u=s.lower(); v=t.lower()
  if k=='GSE7023':z='Normal' if v.startswith('no_kidney_') else 'pRCC' if v.startswith('p') else 'other'
  elif k=='GSE12090':z='chRCC' if v.startswith('chromophobe:') else 'RO' if v.startswith('oncocytoma:') else 'other'
  elif 'mixed' in u:z='other'
  elif 'chromophobe' in u:z='chRCC'
  elif 'oncocytoma' in u:z='RO'
  elif 'papillary' in u:z='pRCC'
  elif 'clear cell' in u:z='ccRCC'
  elif 'normal human kidney' in u:z='Normal'
  else:z='other'
  c[z]+=1
 C[k]=[c[k] for k in order]
source=a.cache/'cross44.xml'
R=E.parse(source)
table=R.find('.//table-wrap[@id="Tab1"]')
if table is None:table=R.findall('.//table-wrap')[0]
actual={}
conditions={'Normal tissue':'Normal','ccRCC':'ccRCC','chRCC':'chRCC','pRCC':'pRCC','Oncocytoma':'RO'}
for tr in table.findall('.//tr'):
 v=[' '.join(' '.join(x.itertext()).split()) for x in tr]
 if v and v[0] in conditions:actual[conditions[v[0]]]=int(v[1])
assert len(actual)==5
dist=[sum(v) for v in zip(*C.values())]
assert dist==[actual[k] for k in order] and sum(dist)==295
main=json.loads(a.main_results.read_text())
over=main['raw_CEL_provenance']['overlap']['GSE8271-GPL4866 | GSE19982']
assert over['identical_original_CELs']==20 and over['paired_labels']=={'RO':10,'chRCC':10}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
out={'file_sha256':{n:sha(a.cache/n) for n in [k+'.matrix' for k in files]+['cross44.xml']},
     'classification_order':order,'GEO_reconstruction':C,'printed_and_reproduced':dist,
     'training_rows':295,'different_raw_CEL_upper_bound_if_both_contributing_series_as_reconstructed':275,
     'confirmed_overlap_of_input_source_files_at_least':20, 'main_results_sha256':sha(a.main_results)}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
