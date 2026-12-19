#!/usr/bin/env python3
"""Recalculate public head-neck sample boundaries, and transparent prognostic comparators."""
import csv,gzip,hashlib,io,itertools,json,math,re,urllib.request
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import stats,optimize,special
FTP="https://ftp.ncbi.nlm.nih.gov/geo/"
G=["GSE30784","GSE41613","GSE42743","GSE65858"]
WANT=set("PLAU CLDN8 CDKN2A CD74 CIITA HLA-DRA AURKA AURKB BIRC5 CDC6 E2F7 UHRF1".split())
THREE={'PLAU':.002,'CLDN8':.048,'CDKN2A':-.012}
def dl(u):
 with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"}),timeout=90) as f:return f.read()
def h(b):return hashlib.sha256(b).hexdigest()
def num(q):
 m=re.search(r"[# ](\d+)$",q.get("title",""));return int(m[1]) if m else None
def fint(t):
 try:return float(t)
 except (TypeError,ValueError):return float("nan")
def ann(k):
 u=FTP+f"platforms/{k[:-3] if len(k)>6 else 'GPL'}nnn/{k}/annot/{k}.annot.gz"
 b=dl(u);A={}
 with gzip.open(io.BytesIO(b),"rt",encoding="latin1") as r:
  for l in r:
   if l.startswith(("#","!","ID\t")):continue
   z=l.split("\t",4)
   if len(z)>3 and re.fullmatch(r"[A-Za-z][A-Za-z0-9._-]*",z[2]):A[z[0]]=z[2]
 return A,{'url':u,'sha256':h(b),'entries':len(A)}
def get(g,a):
 u=FTP+f"series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"
 b=dl(u);D=defaultdict(list);X={}
 with gzip.open(io.BytesIO(b),"rt",encoding="latin1") as r:
  for l in r:
   if l.startswith("!Sample_"):
    k,*z=next(csv.reader([l],delimiter="\t"));D[k[8:]].append(z)
   elif l.startswith("!series_matrix_table_begin"):break
  _,*ids=next(csv.reader([next(r)],delimiter="\t"));assert ids==D["geo_accession"][0]
  for l in r:
   if l.startswith("!series_matrix_table_end"):break
   z,ss=l.rstrip("\r\n").split("\t",1);z=z.strip('"')
   if z not in a or g!="GSE30784" and a[z] not in WANT:continue
   vals=ss.replace('"','').split("\t")
   v=np.array([fint(x) for x in vals]);assert len(v)==len(ids)
   X[z]=v
 M={}
 for j,i in enumerate(ids):
  z={k:D[k][0][j] for k in ("title","data_processing","source_name_ch1","platform_id")}
  for q in D["characteristics_ch1"]:
   k,sep,s=q[j].partition(":")
   if sep:z[k.strip().lower()]=s.strip()
  M[i]=z
 return {"url":u,"sha256":h(b),"m":M,"x":X,
         "metadata_processing":[re.sub(r"[\w.+-]+@[\w.-]+\.\w+","[email]",s) for s in dict.fromkeys(D["data_processing"][0])]}
def lnraw(D,P):
 X=D["x"];A=defaultdict(list)
 for p,v in X.items():
  if p in P:A[P[p]].append((p,v))
 return dict(A)
def ebayes(d,V,df):
 t=np.maximum(V,1e-12);e=np.log(t)-special.digamma(df/2)+np.log(df/2)
 s=np.var(e,ddof=1)-special.polygamma(1,df/2)
 if s<=0:return np.repeat(np.mean(t),len(t)),df*len(t)
 k=optimize.brentq(lambda u:special.polygamma(1,u)-s,1e-8,1e8)
 df0=2*k;v0=np.exp(np.mean(e)+special.digamma(k)-np.log(k))
 return (df*V+df0*v0)/(df+df0),min(df+df0,len(t)*df)
def diff(D,P,removed):
 M=D["m"];ids=list(M)
 a=np.array([i for i,n in enumerate(ids) if M[n]["status"]=="cancer" and n not in removed])
 b=np.array([i for i,n in enumerate(ids) if M[n]["status"]=="control"])
 A=lnraw(D,P);gene=sorted(A);W=np.stack([np.nanmean([v for p,v in A[g]],axis=0) for g in gene])
 # New audit uses deposited log expression, separately for the two pre-specified masks.
 u=np.isfinite(W[:,a]).all(1)&np.isfinite(W[:,b]).all(1)
 H=tuple(np.array(gene)[u]);x=W[u][:,a];y=W[u][:,b];df=len(a)+len(b)-2
 d=x.mean(1)-y.mean(1)
 v=((len(a)-1)*x.var(1,ddof=1)+(len(b)-1)*y.var(1,ddof=1))/df
 w,df0=ebayes(d,v,df)
 p=stats.t.sf(np.abs(d)/np.sqrt(w*(1/len(a)+1/len(b))),df0)*2
 cut=(abs(d)>1)&(p<.05)
 return {g:(float(x),float(y)) for g,x,y in zip(H,d,p)},set(g for g,c in zip(H,cut) if c),{"n_cancers":len(a),"n_controls":len(b),"tested_gene_count":len(H),"native_gene_mean_max":float(np.nanmax(W))}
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
 with ThreadPoolExecutor(8) as p:
  A=dict(zip(("GPL570","GPL10558"),p.map(ann,("GPL570","GPL10558"))))
  D=dict(zip(G,p.map(lambda g:get(g,A["GPL10558" if g=="GSE65858" else "GPL570"][0]),G)))
 B=D["GSE30784"]["m"];V=D["GSE41613"]["m"];I={num(v):i for i,v in B.items()}
 shared={I[num(v)] for v in V.values()};assert len(shared)==97 and all(B[i]["status"]=="cancer" for i in shared)
 w0,S0,i0=diff(D["GSE30784"],A["GPL570"][0],set())
 w1,S1,i1=diff(D["GSE30784"],A["GPL570"][0],shared)
 r1={"full":i0,"without_97":i1,"full_pass":len(S0),"deoverlap_pass":len(S1),"match":len(S0&S1),"exit":len(S0-S1),"enter":len(S1-S0),
   "markers":{g:{"full_DEG":g in S0,"no97_DEG":g in S1,"full_log2fc_p":w0[g],"no97_log2fc_p":w1[g]} for g in sorted(WANT&set(w0)&set(w1))}}
 comps={}
 for g in G[1:]:
  d=D[g];W=lnraw(d,A["GPL10558" if g=="GSE65858" else "GPL570"][0]); M=list(d["m"].values())
  qq=lambda k:np.array([x.get(k,"") for x in M])
  if g=="GSE41613":
   t=np.array([fint(x) for x in qq("fu time")])/12
   disease=qq("vital")=="Dead-oral ca";e=qq("vital")!="Alive";mask=np.ones(len(M),dtype=bool)
   masks={"all_97_OSCC":mask};endem={"all_cause_OS":(t,e),"OSCC_death":(t,disease)}
  elif g=="GSE42743":
   t=np.array([fint(x) for x in qq("futime")])/365.25
   e=qq("alldeath")=="1";disease=qq("osccdeath")=="1"
   ca=qq("tu-vs-nl")=="cancer";oc=qq("oc vs. op")=="Oral cavity"
   masks={"all_cancers":ca,"strict_oral":ca&oc};endem={"all_cause_OS":(t,e),"OSCC_death":(t,disease)}
  else:
   t=np.array([fint(x) for x in qq("os")])/365.25;e=qq("os_event")=="TRUE"
   pfs=np.array([fint(x) for x in qq("pfs")])/365.25;pe=qq("pfs_event")=="TRUE"
   oc=qq("tumor_site")=="Cavum Oris";pri=qq("tumor_type")=="Primary"
   masks={"all_HNSCC":np.ones(len(M),dtype=bool),"every_primary_head_and_neck":pri,"oral_any_phase":oc,"strict_primary_oral":oc&pri,"nonoral_or_missing":~oc}
   endem={"all_cause_OS":(t,e),"PFS":(pfs,pe)}
  med={gene:np.nanmedian(np.stack([v for pr,v in l]),axis=0) for gene,l in W.items() if gene in WANT}
  scores={}
  if set(THREE)<=set(med):
   scores["Zhao_published_formula_native"]=sum(THREE[z]*med[z] for z in THREE)
   scores["Zhao_published_formula_antilig2"]=sum(THREE[z]*np.exp2(med[z]) for z in THREE)
  for gene in ('CD74','CIITA','HLA-DRA'):
   if gene in med:scores[gene+'_native']=med[gene]
  K=[med[z] for z in ('CD74','CIITA','HLA-DRA') if z in med]
  if len(K)==3:
   Z=np.stack(K);scores["CTM_three_marker_proxy_frozen_series_zmean"]=np.mean((Z-Z.mean(1,keepdims=True))/Z.std(1,keepdims=True),axis=0)
  results={}
  for n,x in scores.items():
   rs={}
   fullmask=next(iter(masks.values()))
   c=float(np.median(x[fullmask]))
   for k,b in masks.items():
    rs[k]={en:{"cohort_specific_median":surv(T,E,x,b),"full_series_median":surv(T,E,x,b,c)} for en,(T,E) in endem.items()}
    if n.startswith("Zhao"):
     for en,(T,E) in endem.items():rs[k][en]["Zhao_frozen_published_cutpoint_0.974"]=surv(T,E,x,b,.974)
   results[n]=rs
  R={"url":d["url"],"sha256":d["sha256"],"native_data_processing":d["metadata_processing"],"scores":results,
    "sites":dict(Counter(qq('tumor_site'))),"types":dict(Counter(qq('tumor_type'))),
    "sources":dict(Counter(qq('source_name_ch1'))) if g!="GSE65858" else {"HNSCC unique stored titles":len(M)},
    "vital_labels":dict(Counter(qq('vital'))),"direct_probes":{n:[x[0] for x in W[n]] for n in sorted(WANT&set(W))}}
  if set(THREE)<=set(W):
   Combo=list(itertools.product(*[W[x] for x in THREE]))
   K=[]
   for c0 in Combo:
    vals=sum(THREE[k]*v[1] for k,v in zip(THREE,c0))
    K.append({"probe_ids":[a for a,v in c0],"native_score_max":float(np.max(vals)),"native_score_min":float(np.min(vals)),
        "native_above_published_cutpoint":int((vals>=.974).sum())})
   R["Zhao_all_direct_probe_combinations_native"]=K
  comps[g]=R
 print(json.dumps({"three_gene_and_marker_survival":comps,"GSE30784_feature_exclusion_sensitivity":r1,"platform_annotations":{g:d[1] for g,d in A.items()}},indent=2,allow_nan=False))
if __name__=="__main__":main()
