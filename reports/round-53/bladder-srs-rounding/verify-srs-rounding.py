#!/usr/bin/env python3
"""Conservative time-AUC range from the publication's coefficient rounding alone."""
import argparse,importlib.util,json,numpy as np
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True);p.add_argument('--audit-code',type=Path,required=True);a=p.parse_args()
spec=importlib.util.spec_from_file_location('audit_files',a.audit_code)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
ids,meta,x=m.matrix(a.cache/'GSE13507.matrix.gz')
ann=m.srs_probe(a.cache/'GPL6102.annot.gz',set(m.SRS))
src=m.get_group(meta)
idx=np.flatnonzero(src=='Primary bladder cancer')
G=np.array([np.mean([x[v] for v in ann[k] if v in x],axis=0) for k in m.SRS]).T[idx]
p=[m.map_phen(meta,i) for i in idx]
t=np.array([float(field['survival month']) for field in p])
e=np.array([field['overall survival']=='death' for field in p])
co=np.array(list(m.SRS.values()));R=5e-5
sc=G@co
g0={};surv=1.
for v in np.unique(t):
 g0[v]=surv
 surv*=1.-np.sum((t==v)&~e)/np.sum(t>=v)
res={}
for tim,paper in zip([12,36,60],[.665,.665,.613]):
 cases=(t<tim)&e;ctrls=t>tim
 diff=G[cases,None,:]-G[None,ctrls,:]
 mid=diff@co; radius=np.abs(diff).sum(axis=2)*R
 eps=1e-13
 lo=np.mean((mid-radius)>eps,axis=1); hi=np.mean((mid+radius)>=-eps,axis=1)
 w=np.array([1/g0[v] for v in t[cases]])
 pair=(mid>eps)+.5*(np.abs(mid)<=eps)
 l,h,c=map(float,(np.average(lo,weights=w),np.average(hi,weights=w),np.average(pair.mean(axis=1),weights=w)))
 res[tim]={'lower_AUC_bound':l,'upper_AUC_bound':h,'center_AUC':c,'comparison_pairs':int(mid.size),'ambiguous_comparisons':int(np.sum(np.abs(mid)<=radius+eps)),'publication_AUC':paper,'compatible_after_rounding_to_three_decimals':l-.0005<=paper<=h+.0005}
intervals=np.abs(G).sum(axis=1)*R
min_median=float(np.median(sc-intervals));max_median=float(np.median(sc+intervals))
possible=int(np.sum((sc+intervals>=min_median)&(sc-intervals<=max_median)))
print(json.dumps({'n':len(idx),'half_unit_last_coefficient_digit':R,'AUC_bounds':res,'upper_bound_on_number_of_individual_scores_that_could_equal_any_validation_median':possible},indent=2))
