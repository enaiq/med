#!/usr/bin/env python3
"""Check two-group rounding in Liu et al. and image-split conditional bounds."""
from urllib.request import Request,urlopen
from decimal import Decimal
from fractions import Fraction
import re,json,html,hashlib
U='https://html.rhhz.net/bpxzz/html/2019-2717.htm?view=1'
def get():
 for _ in range(3):
  try:
   with urlopen(Request(U,headers={'User-Agent':'Mozilla/5.0'}),timeout=13) as r:return r.read()
  except OSError as e:last=e
 raise last
def frac(x):return Fraction(Decimal(x))
def inround(x,s):return abs(x-frac(s))<=Fraction(1,20000)
def groups(a1,a2,n=45,m=55):return Fraction(a1,n)/2+Fraction(a2,m)/2
def find(pre,sens,spec,f1):
 feasible=[]
 for p in range(46):
  for q in range(56):
   if inround(groups(p,q),sens):feasible.append((p,q))
 av=[]
 for p in range(46):
  for q in range(56):
   if inround(groups(p,q),spec):av.append((p,q))
 out=[]
 for a,c in feasible:
  for b,d in av:
   if not a+45-b or not c+55-d:continue
   PP=(Fraction(a,a+45-b)+Fraction(c,c+55-d))/2
   F=(Fraction(2*a,2*a+45-b+45-a)+Fraction(2*c,2*c+55-d+55-c))/2
   if inround(PP,pre) and inround(F,f1):
    out.append(dict(TP45=a,TN45=b,TP55=c,TN55=d,mean_precision=float(PP),mean_sensitivity=float(groups(a,c)),
         mean_specificity=float(groups(b,d)),mean_F1=float(F)))
 return dict(recall_pair_candidates=len(feasible),specificity_pair_candidates=len(av),all_four_metric_matches=out)
def calc():
 b=get();t=b.decode('utf-8-sig','replace')
 ts=[x for x in re.findall(r'(?is)<table\b[^>]*>.*?</table>\s*</div>',t) if '0.972' in x and '0.920' in x]
 if not ts:ts=[x for x in re.findall(r'(?is)<table\b[^>]*>.*?</table>\s*</div>',t) if re.search(r'0\.97\s+26',x)]
 if not ts:ts=re.findall(r'(?is)<table\s+id="Table3".*',t)
 assert ts
 clean=lambda s:' '.join(html.unescape(re.sub(r'<[^>]*>',' ',s)).split())
 vals=[]
 for x in re.findall(r'(?is)<tr\b[^>]*>(.*?)</tr>',ts[-1]):
  v=[clean(a) for a in re.findall(r'(?is)<td\b[^>]*>(.*?)</td>',x)]
  if len(v)==6 and all(re.fullmatch(r'0\.\d{4}',a.replace(' ','')) for a in v[1:]):
   vals.append((v[0],*[a.replace(' ','') for a in v[1:]]))
 assert len(vals)==6,vals
 wh=[]
 for name,pre,se,sp,f,auc in vals:
  q=find(pre,se,sp,f)
  u,r=frac(pre)+Fraction(1,20000),frac(se)+Fraction(1,20000)
  q.update(name=name,as_published=dict(precision=pre,sensitivity=se,specificity=sp,F1=f,AUC=auc),
    max_same_weights_harmonic_F1_after_rounding=float(2*u*r/(u+r)),
    minimum_display_F1_after_rounding=float(frac(f)-Fraction(1,20000)))
  wh.append(q)
 print(json.dumps(dict(source=dict(url=U,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()),
     metrics=wh, conditional_within_class_uniform_slice_split_local_site_counts={'malignant':{'scans':22,'slices':116,'probability_lower':1-22/116},
       'benign':{'scans':14,'slices':148,'probability_lower':1-14/148},'test_expected_share_lower':1-(22/200+14/428)/(116/200+148/428)}),indent=2))
if __name__=='__main__':calc()
