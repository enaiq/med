#!/usr/bin/env python3
"""Check rounded confusion matrices, cohort unit and nominal holdout in Wang et al."""
import csv,hashlib,io,urllib.request,json,re,xml.etree.ElementTree as E
from math import comb
from collections import defaultdict,Counter
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
FIG='https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs00261-025-04858-3/MediaObjects/261_2025_4858_Fig5_HTML.png'
PAPER='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12331822/fullTextXML'
CSV='https://raw.githubusercontent.com/DIAGNijmegen/picai_labels/ce4a4723d7c46d882a6cbaacb40ed6c4be86282f/clinical_information/marksheet.csv'
# Fig. 5, native raster: percentages in hundredths of a unit; rows are true ISUP 0...5.
MAT=[
 [[57,16,16,5,3,3],[29,47,15,3,0,6],[18,6,61,9,3,3],[29,0,0,64,0,7],[0,0,22,0,78,0],[0,0,12,0,0,88]],
 [[72,13,8,2,1,4],[24,50,15,6,3,2],[18,9,64,3,3,3],[14,7,0,79,0,0],[11,0,0,0,89,0],[0,0,0,0,0,100]],
 [[74,11,10,4,1,0],[26,47,15,9,3,0],[6,9,79,3,3,0],[7,7,0,86,0,0],[0,0,0,0,100,0],[0,12,0,12,0,76]]
]
def get(u):
 for _ in range(3):
  try:
   q=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 evidence replication'})
   with urllib.request.urlopen(q,timeout=17) as r:b=r.read()
   return b,dict(url=u,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))
  except OSError as e:last=e
 raise last
def intervals(n,rowi,v,loose=False):
 # Inclusive both half ties: conservative for any conventional tie-breaking.
 width=10 if loose and v%10==0 else 1
 lo=max(0,((2*v-width)*n+199)//200);hi=min(n,((2*v+width)*n)//200)
 return lo,hi
def feasible_row(n,row,idx,loose=False):
 bb=[intervals(n,idx,v,loose) for v in row]
 if any(lo>hi for lo,hi in bb):return None
 d=bb[idx]; rest=[v for j,v in enumerate(bb) if j!=idx]
 pp=max(d[0],n-sum(hi for lo,hi in rest));qq=min(d[1],n-sum(lo for lo,hi in rest))
 if pp<=qq:return pp,qq
 return None
def nominal_acc(g,nn):
 return [n for n in range(nn+1) if abs(Fraction(n,nn)-Fraction(g,1000))<=Fraction(1,2000)]
def exposure(groups,K):
 # Exact count of ways to select K exams without splitting any patient.
 N=sum(sz*nn for sz,nn in groups.items());S=[0]*(K+1);S[0]=1
 for size,times in groups.items():
  for _ in range(times):
   for k in range(K,size-1,-1):
    S[k]+=S[k-size]
 p_none=Fraction(S[K],comb(N,K))
 E=sum(Fraction(cnt*(comb(N,K)-(comb(N-s,K) if N-s>=K else 0)-(comb(N-s,K-s) if K>=s else 0)),comb(N,K))
       for s,cnt in groups.items() if s>1)
 return {'hypothetical_uniform_exam_split_test_size':K,'P_any_patient_repeated_between_sides':float(1-p_none),
    'expected_cross_split_patients':float(E)}
def main():
 with ThreadPoolExecutor(3) as e: figures,doc,cla=e.map(get,[FIG,PAPER,CSV])
 rr=list(csv.DictReader(io.StringIO(cla[0].decode('utf-8-sig'))))
 grades=Counter(int(x['case_ISUP']) for x in rr);pats=Counter(x['patient_id'] for x in rr)
 labels=defaultdict(set)
 for x in rr:labels[x['patient_id']].add(x['case_csPCa'])
 group=Counter(pats.values())
 ros=E.fromstring(doc[0])
 kv={}
 for a in ros.findall('.//table-wrap'):
  id=a.attrib.get('id','')
  if id in ('Tab1','Tab2'):
   body=[]
   for t in a.findall('.//tr'):
    body.append([' '.join(i.itertext()).strip() for i in t])
   kv[id]=body
 testrows=kv['Tab2'][-3:]
 acc=[]
 for row in testrows:
  j=next(i for i,s in enumerate(row) if re.sub(r'\s+','',s) in ('PZ','CG','PZ+CG'))
  acc.append(round(float(row[j+3])*1000))
 assert acc==[581,696,722],(acc,testrows)
 supports={};intervals_byrow={}
 for k in range(6):
  t={}
  for s in range(1,min(225,grades[k])+1):
   d=[feasible_row(s,MAT[j][k],k) for j in range(3)]
   if all(z is not None for z in d):t[s]=d
  supports[k]=sorted(t)
  intervals_byrow[k]=t
 # Count the compatible six-row denominators at the nominal test N and the feasible totals up to 225.
 cs={0:1}
 for k in range(6):
  nxt=defaultdict(int)
  for total,c in cs.items():
   for n in supports[k]:
    if total+n<=225:nxt[total+n]+=c
  cs=nxt
 feasible=[s for s in cs if cs[s]]
 def viable_example(rows,s):
  if len(rows)==6:return rows if s==0 else None
  for n in supports[len(rows)]:
   if n>s:break
   ans=viable_example(rows+[n],s-n)
   if ans is not None:return ans
  return None
 minsum=sum(min(v) for v in supports.values())
 low=viable_example([],minsum)
 diagonals=[]
 for j in range(3):
  y=[intervals_byrow[i][n][j] for i,n in enumerate(low)]
  diagonals.append([sum(v[k] for v in y) for k in (0,1)])
 loose_min=[]; broader={0:1}
 for k in range(6):
  tests=[n for n in range(1,min(225,grades[k])+1) if all(feasible_row(n,MAT[j][k],k,True) is not None for j in range(3))]
  loose_min.append(min(tests));new=defaultdict(int)
  for a,b in broader.items():
   for n in tests:
    if a+n<=225:new[a+n]+=b
  broader=new
 print(json.dumps({'sources':{'fig5':figures[1],'europePMC_JATS':doc[1],'PI_CAI_marksheet':cla[1]},
   'table1_grade_counts':dict(sorted(grades.items())),
   'number_public_exams':len(rr),'number_public_patients':len(pats),'exam_multiplicity_histogram':dict(sorted(group.items())),
   'ISUP0_with_source_histology_blank':sum(x['case_ISUP']=='0' and not x['histopath_type'].strip() for x in rr),
   'distinct_patient_with_changing_case_csPCa':sum(len(v)>1 for v in labels.values()),
   'conditional_uniform_test_split':exposure(group,225),
   'fig5_transcribed_2_digit_matrices':MAT,'minimum_cohort_support_for_each_class':{k:min(v) for k,v in supports.items()},
   'lower_bound_common_test_size_all_six_rows':minsum,
   'possible_common_support_configurations_at_225_allowing_all_half_ties':cs.get(225,0),
   'example_common_support_at_225':viable_example([],225) if cs.get(225,0) else None,'table2_accuracy_int_compatible_at_225':[nominal_acc(x,225) for x in acc],
   'compatible_totals_up_to_225':feasible,
   'smallest_common_denominators':low,
   'fig5_integer_diagonal_sum_range_in_smallest_resolution':diagonals,
   'fig5_common_smallest_accuracy_range':[[x/minsum for x in q] for q in diagonals],
   'table2_accuracy_int_compatible_in_fig5_smallest_resolution':[nominal_acc(x,minsum) for x in acc],
   'looser_display_precision_row_minima':loose_min,
   'possible_common_denominator_225_when_allow_single_decimal_precision':broader.get(225,0),
   'table2_accuracy_as_printed':[x/1000 for x in acc]},indent=2))
if __name__=='__main__':main()
