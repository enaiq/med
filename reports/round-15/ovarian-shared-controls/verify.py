#!/usr/bin/env python3
"""GEO ovarian controls and differential-screen sensitivity; Python 3, NumPy/SciPy."""
import csv,gzip,hashlib,io,json,math,re,urllib.request,warnings
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import optimize,special,stats
BASE="https://ftp.ncbi.nlm.nih.gov/geo/"
G=("GSE40595","GSE27651","GSE29450","GSE38666","GSE54388","GSE26712","GSE9891")
TARGET={"PDE8B":.39875641,"RNF128":.625549,"SNAI2":.262769007,"WASF3":.33026376,"PCDH17":.330749957}
CROSSFIT=("GSE27651","GSE29450")
MATRIX_SHA={
  "GSE40595": "0557434854cba76945230825247eebda732a157b81ec10334d82621185b5d7e5",
  "GSE27651": "1ff60dfd9fab38c67d9cfd7e5a6c133b5124d5094b1982eac0fe0feac0305ac7",
  "GSE29450": "cad641c00a7e078d9fd723f06949449583d5263ec7967b0ece793589cc4c5022",
  "GSE38666": "300ceb8b9c545eb462503044560e8219209e3caac86e38396229edc68f48a211",
  "GSE54388": "973da0e6b11d0411485699cbd0584e7767cb3e705ded458c011b2fcc9e19d792",
  "GSE26712": "2bc70b914cac7052ab1dcc1215ab0ca179753be7549e97853360a8fb63b27a3a",
  "GSE9891": "bc6d88539b6c77d3bab3b51410b096b05bf91115d3c0eca890c414f605ac2ab6"
}
CEL_SHA={
 "GSM372258":"62844045fb69cbb9ee7e296cbeb30d082273c050462b0c54996c4b0d0945fbc7",
 "GSM372259":"a940b91fb83c2ad23d422e7ea132b87a2263f4497ce2c9ed42017b25008860a6",
 "GSM372260":"bdc2499f9ec131202123aa54f9b0ab081b0b4b55ab7197ad50f0536d5f60fd25",
 "GSM372261":"13111bc7275b2e3271c1acce7ac6ca321ba7cb80e28ebc001ff338301b0a78f8",
 "GSM372262":"d02f32db153b35994780a61f007d68d2062f11799aab1779dca007b5fe2492b3",
 "GSM372263":"e01513f76822c4570bcf1d7a5fb7ff93d960178b695538536c0c7d85b5f425ed",
}
def dload(u):
 Q=urllib.request.Request(u,headers={"User-Agent":"Mozilla/5.0"})
 with urllib.request.urlopen(Q,timeout=90) as f:return f.read()
def digest(b):return hashlib.sha256(b).hexdigest()
def matrix(g):
 u=BASE+f"series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz"
 b=dload(u); h=digest(b)
 if g in MATRIX_SHA:assert h==MATRIX_SHA[g],(g,h)
 a=defaultdict(list)
 with gzip.open(io.BytesIO(b),"rt",encoding="latin1") as f:
  for l in f:
   if l.startswith("!Sample_"):
    k,*v=next(csv.reader([l],delimiter="\t"));a[k[8:]].append(v)
   elif l.startswith("!series_matrix_table_begin"):break
  p,*ids=next(csv.reader([next(f)],delimiter="\t"));assert ids==a["geo_accession"][0]
  probes=[];cells=[]
  for l in f:
   if l.startswith("!series_matrix_table_end"):break
   key,v=l.strip().split("\t",1)
   v=re.sub(r'(?i)\b(?:null|na)\b','NaN',v).replace('"','')
   try:
    q=np.fromstring(v,sep="\t")
    if len(q)!=len(ids):q=np.array([float(x) if x else np.nan for x in v.split("\t")])
   except ValueError:
    q=np.array([float(x) if x.lower() not in ("","null","na","nan") else np.nan for x in v.split("\t")])
   assert len(q)==len(ids)
   probes.append(key.strip('"'));cells.append(q)
 meta={}
 for j,i in enumerate(ids):
  m={k:[L[j] for L in a[k] if L[j]] for k in ("title","source_name_ch1","supplementary_file")}
  m.update({k.lower().strip():v.strip() for k,v in [L[j].split(':',1) for L in a["characteristics_ch1"] if ':' in L[j]]})
  meta[i]=m
 X=np.array(cells)
 return {"url":u,"sha256":h,"headers":meta,"probes":probes,"x":X}
def label(g,m):
 q=m["source_name_ch1"][0].lower();t=m.get("tissue","").lower()
 if g=="GSE27651":
  return "normal" if "normal ovar" in t else "borderline" if "low-malignant" in t else "tumour"
 if g=="GSE29450":return "normal" if q=="normal" else "tumour"
 if g=="GSE40595":return "discard_stroma" if "stroma" in q else "normal" if "surface" in q else "tumour"
 if g=="GSE38666":return "discard_stroma" if "stroma" in q else "normal" if "surface" in q else "tumour"
 if g=="GSE54388":return "normal" if "surface" in q else "tumour"
 if g=="GSE26712":return "normal" if "normal" in t else "tumour"
 if g=="GSE9891":return m["type"].lower()
 raise KeyError(g)
def normal_prefix(m):
 z=re.search(r"HOSE\s*(\d+)",m["title"][0],re.I);return "HOSE"+z[1] if z else None
def raw(g,i,m):
 U=[u for u in m["supplementary_file"] if u.casefold().endswith(".cel.gz")];assert len(U)==1
 u=U[0].replace("ftp:","https:",1);a=dload(u);b=gzip.decompress(a)
 return {"series":g,"gsm":i,"control":normal_prefix(m),"url":u,"gzip_sha256":digest(a),"cel_sha256":digest(b),"cel_bytes":len(b)}
def ann(platform):
 u=BASE+f"platforms/{platform[:-3] if len(platform)>6 else 'GPL'}nnn/{platform}/annot/{platform}.annot.gz"
 b=dload(u);d={}
 with gzip.open(io.BytesIO(b),"rt",encoding="latin1") as f:
  for l in f:
   if l.startswith(("!","#","ID\t")):continue
   z=l.split("\t")
   if len(z)>3 and re.fullmatch(r"[A-Za-z][A-Za-z0-9._-]*",z[2]):d[z[0]]=z[2]
 return d,{"url":u,"sha256":digest(b),"n_direct":len(d)}
def base_transform(g,x):
 if g in ("GSE27651","GSE38666"):
  return np.log2(np.maximum(x,1))
 return x
def moderated(v,D):
 v=np.maximum(v,1e-12)
 e=np.log(v)-special.digamma(D/2)+np.log(D/2)
 ev=np.var(e,ddof=1)-special.polygamma(1,D/2)
 if ev>0:
  h=optimize.brentq(lambda d:special.polygamma(1,d)-ev,1e-8,1e8)
  d0=2*h;s20=np.exp(e.mean()+special.digamma(h)-np.log(h))
  return (v*D+d0*s20)/(D+d0),min(D+d0,D*len(v)),d0,float(s20)
 return np.repeat(v.mean(),len(v)),float(D*len(v)),None,float(v.mean())
def fit(dat,g,drop=(),border=True,kind="moderated"):
 M=dat["headers"];ids=list(M);lab=[label(g,m) for m in M.values()]
 T=np.array([j for j,v in enumerate(lab) if v=="tumour" or (border and v=="borderline")])
 N=np.array([j for j,v in enumerate(lab) if v=="normal" and ids[j] not in drop])
 X=base_transform(g,dat["x"]);f=np.isfinite(X[:,T]).all(axis=1)&np.isfinite(X[:,N]).all(axis=1)
 x,y=X[f][:,T],X[f][:,N];d=x.mean(1)-y.mean(1);a,b=len(T),len(N);D=a+b-2
 sp=((a-1)*x.var(1,ddof=1)+(b-1)*y.var(1,ddof=1))/D
 sigma,df,d0,s0=moderated(sp,D)
 if kind=="welch":
  s1=x.var(1,ddof=1)/a;s2=y.var(1,ddof=1)/b;V=s1+s2
  dfw=np.divide(V*V,s1*s1/(a-1)+s2*s2/(b-1),out=np.full_like(V,float(D)),where=V>0)
  p=2*stats.t.sf(np.abs(d)/np.sqrt(np.maximum(V,1e-12)),dfw)
 else:p=2*stats.t.sf(np.abs(d)/np.sqrt(sigma*(1/a+1/b)),df)
 probe=np.array(dat["probes"])[f];pass_=(np.abs(d)>=1)&(p<.05)
 return {i:(float(v),float(w)) for i,v,w in zip(probe,d,p)},{i:(1 if v>0 else -1) for i,v in zip(probe[pass_],d[pass_])},{"tumour":a,"normal":b,"analysed_probes":int(f.sum()),"prior_df":d0,"prior_variance":s0,"selected":int(pass_.sum())}
def logrank(t,e,g):
 s=v=0.
 for u in np.unique(t[e]):
  A=t>=u;B=(t==u)&e;n=A.sum();d=B.sum();h=(g&A).sum();s+=(B&g).sum()-d*h/n
  if n>1:v+=d*h*(n-h)*(n-d)/(n*n*(n-1))
 return {"p":float(stats.chi2.sf(s*s/v,1)),"high_n":int(g.sum()),"low_n":int((~g).sum()),"high_events":int((e&g).sum()),"low_events":int((e&~g).sum())}
def km_auc(t,e,x,t0):
 # Cumulative/dynamic AUC with the ordinary KM evaluation of censoring.
 case=(t<=t0)&e;ctrl=t>t0
 if not(case.any() and ctrl.any()):return None
 gv={};g=1.
 for u in np.unique(t[t<=t0]):
  gv[u]=g;g*=1-((t==u)&~e).sum()/(t>=u).sum()
 w=np.array([1/gv[u] for u in t[case]])
 D=x[case,None]-x[None,ctrl]
 return float(w@((D>0)+.5*(D==0)).mean(1)/w.sum())
def prognostic(D,annot):
 P={}
 for z in ("GSE26712","GSE9891"):
  d=D[z];m=d["headers"]
  aa={g:[p for p in d["probes"] if annot.get(p)==g] for g in TARGET}
  zI={p:j for j,p in enumerate(d["probes"])}
  M=np.stack([np.nanmedian(d["x"][[zI[p] for p in aa[g]]],axis=0) for g in TARGET]).T
  P[z]=(m,aa,M)
 A={};B={}
 for mode in ("native","training_standardized","cohort_standardized"):
  train=val=None
  for z,(m,aa,X0) in P.items():
   check=list(m.values());select=np.array([label(z,q) in ("tumour","malignant") for q in check])
   X=X0[select]
   if z=="GSE26712":mu=X.mean(0);sd=X.std(0)
   if z=="GSE9891":
    if mode=="training_standardized":u=(X0-mu)/sd
    elif mode=="cohort_standardized":u=(X0-X.mean(0))/X.std(0)
    else:u=X0
    all_x=u@np.array(list(TARGET.values()))
   if mode=="training_standardized":X=(X-mu)/sd
   if mode=="cohort_standardized":X=(X-X.mean(0))/X.std(0)
   x=X@np.array(list(TARGET.values()))
   if z=="GSE26712":
    t=np.array([float(q["survival years"]) for q,i in zip(check,select) if i])
    E=np.array([q["status"].startswith("DOD") for q,i in zip(check,select) if i])
    mid=float(np.median(x));K=logrank(t,E,x>mid)
    train={"median":mid,"curve":K,"ipcw_aucs":[km_auc(t,E,x,i) for i in (1,2,3)],"model_probes":aa}
   else:
    q0=np.array([q.get("primary.site","")=="Ovary" for q,i in zip(check,select) if i])
    val={"all_285_score_high":int((all_x>mid).sum()),"all_285_score_low":int((all_x<=mid).sum()),"malignant_count":len(x),"malignant_high":int((x>mid).sum()),"malignant_low":int((x<=mid).sum()),
         "ovary_malignant_count":int(q0.sum()),"ovary_malignant_high":int(((x>mid)&q0).sum()),
         "ovary_malignant_low":int(((x<=mid)&q0).sum()),"model_probes":aa}
  A[mode]={"train_GSE26712":train,"all_val_malignant_GSE9891_labels":val}
 return A
def main():
 with ThreadPoolExecutor(14) as pool:
  D=dict(zip(G,pool.map(matrix,G)))
  a,annotation=ann("GPL570")
  # Only common GPL96/GPL570 direct Affymetrix mappings are used for frozen transfer.
  b,platform96=ann("GPL96")
  pairs={}
  for g in CROSSFIT:
   P={normal_prefix(m):(i,m) for i,m in D[g]["headers"].items() if label(g,m)=="normal"}
   pairs[g]=P
  shared=set(pairs[CROSSFIT[0]])&set(pairs[CROSSFIT[1]])
  assert len(shared)==6 and len(pairs[CROSSFIT[0]])==6 and len(pairs[CROSSFIT[1]])==10
  manifests={}
  for j in pool.map(lambda q:raw(*q),[(g,*pairs[g][s]) for g in CROSSFIT for s in sorted(shared)]):
   manifests[(j["series"],j["control"])]=j
  records=[]
  for s in sorted(shared):
   u,v=(manifests[g,s] for g in CROSSFIT)
   assert u["cel_sha256"]==v["cel_sha256"]==CEL_SHA[u["gsm"]]
   records.append({"control":s,"source":u,"duplicate":v})
  ds={"original_matrix":{},"drop_reused_normal_from_GSE29450":{},"strict_carcinoma_labels":{}}
  det={};genes={};bench={}
  for kind in ("moderated","welch"):
   root={};fmap={}
   for comp in ds:
    table={};hit={};S={};F={};co={};droponly={pairs["GSE29450"][s][0] for s in shared}
    for g in G[:5]:
     effect,L,criteria=fit(D[g],g,droponly if g=="GSE29450" and comp!="original_matrix" else (),comp!="strict_carcinoma_labels",kind)
     hit[g]=L;co[g]=criteria
     S[g]={(a[p],k) for p,k in L.items() if p in a}
     F[g]={gene:[(p,*effect[p]) for p,s in a.items() if s==gene and p in effect] for gene in TARGET}
    for g in G[:5]:
     tab={v:k for v,k in hit[g].items()}
     table[g]={"summary":co[g],"risk_genes_direct_probes":F[g]}
    probe=set.intersection(*[{(p,d) for p,d in L.items()} for L in hit.values()])
    gene=set.intersection(*S.values())
    fmap[comp]=(gene,probe)
    root[comp]={"each_series":table,"common_consistent_direction_probe_count":len(probe),
      "common_consistent_direction_gene_count":len(gene),
      "common_risk_genes":[list(x) for x in sorted(gene) if x[0] in TARGET]}
   B,X=fmap["original_matrix"];A,Y=fmap["drop_reused_normal_from_GSE29450"]
   root["dedup_comparison"]={"gene_overlap":len(B&A),"gene_exit":len(B-A),"gene_enter":len(A-B),
     "probe_overlap":len(X&Y),"probe_exit":len(X-Y),"probe_enter":len(Y-X),
     "gene_exit_examples":[list(x) for x in sorted(B-A)[:25]],"gene_enter_examples":[list(x) for x in sorted(A-B)[:25]]}
   det[kind]=root
  common_annot={p:g for p,g in a.items() if b.get(p)==g and g in TARGET}
  gp=prognostic(D,common_annot)
  matrix_metadata={g:{"url":d["url"],"sha256":d["sha256"],"n":len(d["headers"]),
    "groups":dict(Counter(label(g,m) for m in d["headers"].values())), "native_min":float(np.nanmin(d["x"])),
    "native_max":float(np.nanmax(d["x"]))} for g,d in D.items()}
  print(json.dumps({"raw_cel_pairs":records,"matrix_sources":matrix_metadata,"platform_annotations":[annotation,platform96],
                    "statistical_sensitivity":det,"exploratory_frozen_score":gp},indent=2,allow_nan=False))
if __name__=="__main__":main()
