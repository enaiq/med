#!/usr/bin/env python3
"""Recalculate QIMS binary diagnostic values and all feasible paired McNemar tests."""
import urllib.request,hashlib,html,re,json,io,statistics
from math import comb
from fractions import Fraction
U='https://qims.amegroups.org/article/view/92623/html'
def fetch(u):
 for _ in range(3):
  try:
   with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0 replication audit'}),timeout=17) as r:
    b=r.read()
   return b,dict(url=u,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
  except OSError as e:last=e
 raise last
def trim(x):return ' '.join(html.unescape(re.sub('<[^>]*>',' ',x)).split())
def calculations(B):
 h=B.decode('utf-8-sig','replace')
 vv=[s for s in re.findall(r'(?is)<table\b[^>]*>.*?</table>',h) if re.search(r'Sensitivity',trim(s),re.I) and 'AM2' in trim(s)]
 if len(vv)!=1:raise ValueError(f'found {len(vv)} candidate tables')
 rows=[]
 for v in re.findall(r'(?is)<tr\b[^>]*>(.*?)</tr>',vv[0]):
  a=[trim(s) for s in re.findall(r'(?is)<td\b[^>]*>(.*?)</td>',v)]
  mm=[(i,x) for i,x in enumerate(a) if x in ('PM1','PM2','AM1','AM2')]
  if not mm:continue
  i,m=mm[0];z=a[i+1:]
  assert len(z)==10,(i,z)
  pv,nv,tp,tn,fp,fn=map(int,z[0:6])
  assert tp+fp==pv and tn+fn==nv
  n=tp+tn+fp+fn
  assert n in (396,142)
  x=dict(data='internal' if n==396 else 'external',method=m,N=n,predicted_pos=pv,predicted_neg=nv,TP=tp,TN=tn,FP=fp,FN=fn,
      sensitivity_reported=float(z[6]),specificity_reported=float(z[7]),accuracy_reported=float(z[8]),AUC_reported=float(z[9]))
  x.update(sensitivity_calculated=100*tp/(tp+fn),specificity_calculated=100*tn/(tn+fp),accuracy_calculated=100*(tp+tn)/n)
  x['printed_rounding_disagreements']=[n for n in ('sensitivity','specificity','accuracy') if abs(x[n+'_reported']-x[n+'_calculated'])>.05+1e-11]
  rows.append(x)
 assert len(rows)==8
 singles=[s for s in re.findall(r'(?is)<table\b[^>]*>.*?</table>',h) if '1 lesion' in trim(s) and '4 lesions' in trim(s)]
 assert len(singles)==1
 lesion_counts=[None]*4
 for v in re.findall(r'(?is)<tr\b[^>]*>(.*?)</tr>',singles[0]):
  a=[trim(s) for s in re.findall(r'(?is)<td\b[^>]*>(.*?)</td>',v)]
  if a and re.fullmatch(r'[1-4] lesions?',a[0]):
   lesion_counts[int(a[0][0])-1]=list(map(int,a[1:]))
 assert all(lesion_counts)
 def ndev(maxcases):
  a=[j for j,z in enumerate(lesion_counts,1) for _ in range(z[0])]
  return sum(sorted(a,reverse=True)[:maxcases])
 assert 297==sum(z[0] for z in lesion_counts)
 # Numerical invariants from the article's distinct candidate ROC models.
 def mr(a,b,n):
  lo,hi=max(0,a+b-n),min(a,b)
  p=[];q=[]
  for h in range(lo,hi+1):
   x,y=a-h,b-h;d=x+y
   p.append(min(Fraction(1),Fraction(2*sum(comb(d,k) for k in range(min(x,y)+1)),2**d)))
  return dict(old_correct=a,new_correct=b,matched_total=n,
     possible_discordant_total_range=[a+b-2*hi,a+b-2*lo],exact_two_sided_p_min=float(min(p)),exact_two_sided_p_max=float(max(p)),
     allows_p_below_0_001=min(p)<Fraction(1,1000))
 combos={}
 for nm in ('internal','external'):
  by={v['method']:v for v in rows if v['data']==nm}
  for i in (1,2):
   a,b=by[f'PM{i}'],by[f'AM{i}']
   assert a['TP']+a['FN']==b['TP']+b['FN'] and a['TN']+a['FP']==b['TN']+b['FP']
   combos[nm+str(i)]={'sensitivity':mr(a['TP'],b['TP'],a['TP']+a['FN']),
                     'specificity':mr(a['TN'],b['TN'],a['TN']+a['FP']),
                     'accuracy_if_same_paired_test':mr(a['TP']+a['TN'],b['TP']+b['TN'],a['N'])}
 return {'table2':rows,'exact_paired_McNemar_feasible_range':combos,'table1_lesion_multiplicity_dev_test_rows_for_1_to_4_lesions':lesion_counts,
         'development_original_lesion_count':sum((i+1)*z[0] for i,z in enumerate(lesion_counts)),
         'upper_bounds_original_lesions_if_internal_holdout_59_or_60_patients':[ndev(i) for i in (59,60)],
         'printed_internal_n':396,'printed_augmented_binary_task_per_sequence':1980,
         'printed_augmented_binary_task_fraction_equal_to_internal_table_n':396/1980,
         'printed_observation_units':{'development':297,'independent_external_patients':99,'independent_external_lesion_rows':142}}
if __name__=='__main__':
 b,src=fetch(U)
 print(json.dumps(dict(source=src,**calculations(b)),indent=2))
