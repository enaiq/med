#!/usr/bin/env python3
"""Compare a six-marker head/neck survival profile before and after oral restriction."""
import urllib.request,csv,gzip,io,hashlib,json,re
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import stats
ROOT="https://tcga.xenahubs.net/download/TCGA.HNSC.sampleMap/"
MARK={'AURKA':298,'AURKB':140,'CDC6':323,'BIRC5':191,'E2F7':326,'UHRF1':264}
ORAL={'Alveolar Ridge','Buccal Mucosa','Floor of mouth','Hard Palate','Lip','Oral Cavity','Oral Tongue'}
def dl(s):
 url=ROOT+s
 with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=90) as f:b=f.read()
 if b[:2]==b'\x1f\x8b':r=gzip.decompress(b)
 else:r=b
 return r,{"url":url,"download_sha256":hashlib.sha256(b).hexdigest(),"unzipped_sha256":hashlib.sha256(r).hexdigest(),"native_bytes":len(r)}
def fint(x):
 try:return float(x)
 except (TypeError,ValueError):return float('nan')
def logrank(t,e,g):
 q=v=0.
 for u in np.unique(t[e]):
  R=t>=u;D=(t==u)&e;a=R.sum();b=D.sum();k=(g&R).sum();q+=(g&D).sum()-b*k/a
  if a>1:v+=b*k*(a-k)*(a-b)/(a*a*(a-1))
 return {"low_n":int((~g).sum()),"high_n":int(g.sum()),"events_high":int((g&e).sum()),"events_low":int((~g&e).sum()),
  "logrank_p":float(stats.chi2.sf(q*q/v,1)) if v>0 else None}
def auc(t,e,x,t0):
 C=(t<=t0)&e;R=t>t0
 if not (C.any() and R.any()):return None
 gv={};g=1.
 for u in np.unique(t[t<=t0]):
  gv[u]=g;g*=1-((t==u)&~e).sum()/(t>=u).sum()
 w=np.array([1/gv[u] for u in t[C]])
 W=x[C,None]-x[None,R]
 return float(w@((W>0)+.5*(W==0)).mean(1)/w.sum())
def surv(t,e,x,mask,threshold=None):
 mask=mask&np.isfinite(x)&np.isfinite(t)&(t>=0)
 t,e,x=t[mask],e[mask],x[mask]
 c=float(np.median(x) if threshold is None else threshold)
 group=x>=c if threshold is not None else x>c
 return {"n":len(x),"events":int(e.sum()),"min_time":float(t.min()),"max_time":float(t.max()),"score_neutral":c,
  "score_min":float(x.min()),"score_max":float(x.max()),**logrank(t,e,group),
  "ipcw_AUC_1y_3y_5y":[auc(t,e,x,k) for k in (1,3,5)]}

def main():
 with ThreadPoolExecutor(2) as p:
  C,X=tuple(p.map(dl,["HNSC_clinicalMatrix","HiSeqV2.gz"]))
 m=set();M={}
 with io.StringIO(C[0].decode()) as f:
  rd=csv.DictReader(f,delimiter='\t');cols=rd.fieldnames
  for row in rd:
   s=row[cols[0]]
   if s in M:raise ValueError(s)
   M[s]=row
 with io.StringIO(X[0].decode()) as f:
  rd=csv.reader(f,delimiter='\t');hdr=next(rd)[1:];B={}
  for r in rd:
   if r[0] in MARK:B[r[0]]=np.array([fint(x) for x in r[1:]])
 assert set(MARK)==set(B),(list(B),len(hdr),cols[0])
 eligible=[]
 for j,s in enumerate(hdr):
  if s in M and M[s]['sample_type']=='Primary Tumor':
   R=M[s]
   if R['vital_status'] not in ('LIVING','DECEASED'):continue
   E=int(R['vital_status']=='DECEASED')
   t=fint(R['days_to_death'] if E else R['days_to_last_followup'])
   if not np.isfinite(t) or t<=0:continue
   eligible.append((s[:12],s,j,t,E,R['anatomic_neoplasm_subdivision']))
 F={}
 for r in sorted(eligible):F.setdefault(r[0],r)
 sel=list(F.values());J=np.array([e[2] for e in sel]);T=np.array([e[3]/365.25 for e in sel]);E=np.array([bool(e[4]) for e in sel])
 oc=np.array([e[5] in ORAL for e in sel])
 ost={}
 for g,n in MARK.items():
  b=B[g][J]
  # Choose a deterministic observed quantile giving the published high-group fraction under this source version.
  # Keep the threshold fixed for anatomical restrictions; separate median is a declared sensitivity.
  bb=np.sort(b);ih=int(round(n/499*len(b))); cut=float((bb[-ih]+bb[-ih-1])/2)
  ost[g]={
        'fig4_reported_high_low':[n,499-n],'pan_series_fig4_fraction_cutpoint':cut,
        'full_fixed_fraction':surv(T,E,b,np.ones(len(b),dtype=bool),cut),
        'oral_fixed_fraction':surv(T,E,b,oc,cut),
        'full_local_median':surv(T,E,b,np.ones(len(b),dtype=bool)),
        'oral_local_median':surv(T,E,b,oc),
        'oral_fixed_full_median':surv(T,E,b,oc,float(np.median(b)))}
 print(json.dumps({'inputs':[C[1],X[1]],'followup_rule':'death time for deceased, last follow-up for living; positive days; one primary RNA sample per case',
   'site_definition':sorted(ORAL),'all_primary_data_rows_before_donor_deduplication':len(eligible),
   'deduplicated_eligible_primary_cases':len(sel),'eligible_primary_cavum_oris_plus_named_oral':int(oc.sum()),
   'site_counts':dict(Counter(r[5] for r in sel)),
   'comparators':ost},indent=2,allow_nan=False))
if __name__=="__main__":main()
