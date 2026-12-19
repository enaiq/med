#!/usr/bin/env python3
"""Recompute Kather et al. Table 1 TCGA OS; publish aggregate results only.
Requires Python 3, openpyxl, NumPy and SciPy.
"""
import hashlib, io, json, math, re, urllib.request, zipfile
from pathlib import PurePosixPath
import numpy as np
from openpyxl import load_workbook
from scipy.optimize import minimize
from scipy.stats import norm
ROOT='https://raw.githubusercontent.com/jnkather/deep-stroma-histology/97b5448/'
TAG='https://codeload.github.com/jnkather/deep-stroma-histology/zip/refs/tags/v0.2'
INPUTS={'SCORE_APPLY_v1.R':'4fb2bf9c2b404c226a41bf29c09cb2c339a50b2185f9a233f681c20703b25733',
        'TCGA_MEASUREMENTS.xlsx':'fef5a563a2cc616ae577eea316b6ea7b3f48345aba18da78fff6b8027afa924a'}
def get(u):
 q=urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'})
 with urllib.request.urlopen(q,timeout=25) as r:return r.read()
def digest(b):return hashlib.sha256(b).hexdigest()
pack=get(TAG)
entries={PurePosixPath(n).name for n in zipfile.ZipFile(io.BytesIO(pack)).namelist() if n.endswith(('.xlsx','.R'))}
raw={n:get(ROOT+n) for n in INPUTS}
assert all(digest(raw[n])==h for n,h in INPUTS.items())
s=raw['SCORE_APPLY_v1.R'].decode()
def vec(k):
 expr=re.search(r'^'+k+r'\s*=\s*c\(([^)]*)\)',s,re.M).group(1)
 return np.array([float(x) for x in expr.split(',')][1:])
cuts=vec('allCuts')
weight=vec('allWeights')
bound=float(re.search(r'medianTrainingSet <- ([0-9.]+)',s).group(1))
sh=load_workbook(io.BytesIO(raw['TCGA_MEASUREMENTS.xlsx']),read_only=True,data_only=True).active
rows=iter(sh.values)
head=list(next(rows))
d=[dict(zip(head,row)) for row in rows]
kept=[r for r in d if all(isinstance(r.get(n),(int,float)) for n in head[1:10]+['days_to_event','vital_status','cleanstage','years_to_birth']) and r['gender'] is not None]
t=np.array([r['days_to_event']/365.25 for r in kept])
event=np.array([r['vital_status'] for r in kept])
stage=np.array([r['cleanstage'] for r in kept])
genders=sorted({r['gender'] for r in kept})
sex=np.array([r['gender']==genders[1] for r in kept])
age=np.array([r['years_to_birth']/10 for r in kept])
activity=np.array([[r[n] for n in head[1:10]] for r in kept])
selected=weight>=1
score=np.sum((activity[:,selected]>=cuts[selected])*weight[selected],axis=1)
published_class=score>=bound
os_rows=[r for r in d if all(isinstance(r.get(n),(int,float)) for n in head[1:10]+['days_to_event','vital_status'])]
os_activity=np.array([[r[n] for n in head[1:10]] for r in os_rows])
os_score=np.sum((os_activity[:,selected]>=cuts[selected])*weight[selected],axis=1)
os_time=np.array([r['days_to_event']/365.25 for r in os_rows])
os_event=np.array([r['vital_status'] for r in os_rows])
integer_score=np.sum((activity[:,selected]>=cuts[selected])*np.rint(1000*weight[selected]).astype(int),axis=1)
integer_bound=round(1000*bound)
assert np.array_equal(published_class,integer_score>=integer_bound)
def fit(t,e,x):
 x=np.column_stack(x).astype(float)
 x-=x.mean(axis=0)
 xx=x[:,:,None]*x[:,None,:]
 sets=[]
 for ti in np.unique(t[e==1]):
  deaths=(t==ti)&(e==1)
  risk=(t>=ti)
  sets.append((deaths,risk,np.arange(deaths.sum())/deaths.sum()))
 def calc(b):
  η=x@b; w=np.exp(η)
  loss=0.; g=np.zeros(x.shape[1]); h=np.zeros((x.shape[1],x.shape[1]))
  for death,risk,f in sets:
   a=np.sum(w[risk])-f*np.sum(w[death])
   s1=np.einsum('i,ij->j',w[risk],x[risk])[None,:]-f[:,None]*np.einsum('i,ij->j',w[death],x[death])[None,:]
   s2=np.einsum('i,ijk->jk',w[risk],xx[risk])[None,:,:]-f[:,None,None]*np.einsum('i,ijk->jk',w[death],xx[death])[None,:,:]
   u=s1/a[:,None]
   loss+=np.log(a).sum()-η[death].sum()
   g+=u.sum(axis=0)-x[death].sum(axis=0)
   h+=np.sum(s2/a[:,None,None]-u[:,:,None]*u[:,None,:],axis=0)
  return loss,g,h
 m=minimize(lambda b:calc(b)[:2],np.zeros(x.shape[1]),jac=True,method='BFGS',options={'gtol':1e-7})
 _,g,h=calc(m.x)
 assert np.linalg.norm(g)<1e-4,(m.message,g)
 b=float(m.x[0]); se=float(np.sqrt(np.linalg.inv(h)[0,0])); z=norm.ppf(.975)
 return {'HR':math.exp(b),'CI95':list(np.exp([b-z*se,b+z*se])),'wald_p':float(2*norm.sf(abs(b/se)))}

out={'github_tag_archive_sha256':digest(pack),'archive_analysis_inputs':sorted(entries),'input_sha256':INPUTS,
     'dachs_required_in_apply_script':'DACHS_MEASUREMENTS.xlsx' in s,'n_xlsx':len(d),'complete_n':len(t),'events':int(event.sum()),
     'features':[n for n,v in zip(head[1:10],selected) if v],
     'bound':bound,'frozen_median_recalculated':float(np.median(score)),
     'score_ge_bound_n':int(published_class.sum()),
     'score_eq_bound_n':int(sum(integer_score==integer_bound)),
     'score_gt_bound_n':int(sum(integer_score>integer_bound)),
     'as_code_adjusted_linear_stage':fit(t,event,[published_class,stage,sex,age]),
     'stage_as_factor_sensitivity':fit(t,event,[published_class,stage==2,stage==3,stage==4,sex,age]),
     'all_endpoint_complete_unadjusted':fit(os_time,os_event,[os_score>=bound]),
     'all_endpoint_complete_n':len(os_rows),'all_endpoint_complete_events':int(os_event.sum()),
     'adjusted_complete_subset_unadjusted':fit(t,event,[published_class]),
     'strict_greater_sensitivity':fit(t,event,[integer_score>integer_bound,stage,sex,age])}
print(json.dumps(out,indent=2))
