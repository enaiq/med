#!/usr/bin/env python3
"""Fixed published STS coefficients under explicit public-matrix processing.

No model refitting for RRSM; separate ERO1A positive-control Cox reproduction.
This package emits cohort aggregates only.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import re
from urllib.request import urlopen
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm, spearmanr, rankdata

A,B,C="GSE21050","GSE71118","GSE71119"
GENES=("COL6A3","FZD7","ITPKA","PRKAG1")
BETA=np.array([.21426,-.26790,.23888,-.29810])
PROBES={"COL6A3":("201438_at",),"FZD7":("203705_s_at","203706_s_at"),
        "ITPKA":("205874_at",),"PRKAG1":("201805_at",)}
ERO=("222646_s_at","218498_s_at","225750_at")
FT="https://ftp.ncbi.nlm.nih.gov/geo/series/"
URLS={
    "a-matrix.gz":FT+"GSE21nnn/GSE21050/matrix/GSE21050_series_matrix.txt.gz",
    "b-matrix.gz":FT+"GSE71nnn/GSE71118/matrix/GSE71118_series_matrix.txt.gz",
    "c-matrix.gz":FT+"GSE71nnn/GSE71119/suppl/GSE71119_Expression_RNAseq_136_frozen_sarcomas.tsv.gz",
    "gpl570-annot.gz":"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
}
for g in (A,B,C):
    URLS[g+"-brief.soft"]="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="+g+"&targ=all&form=text&view=brief"

def fetch(job):
    name,url,cache,offline=job
    f=cache/name
    if not f.is_file():
        if offline: raise RuntimeError("Needed public archive missing from cache")
        with urlopen(url,timeout=100) as rr, f.open("wb") as w:
            for b in iter(lambda:rr.read(1<<20),b""): w.write(b)
    return f

def meta(p):
    rows={}; row=None
    for line in p.read_text().splitlines():
        h,eq,val=line.partition(" = ")
        if not eq: continue
        if h=="^SAMPLE":
            row={};rows[val]=row
        elif row is not None:
            if h in ("!Sample_title","!Sample_description","!Sample_source_name_ch1"):
                row[h]=val
            if h=="!Sample_characteristics_ch1":
                a,_,b=val.partition(": ");row[a]=b
    return rows

def getmatrix(f,wanted,array):
    with gzip.open(f,"rt") as stream:
        if array:
            for line in stream:
                if line.startswith("!series_matrix_table_begin"): break
        keys=next(stream).rstrip().split("\t")[1:]
        keys=[v.strip('"') for v in keys]
        out={}
        for line in stream:
            a,_,b=line.partition("\t")
            probe=a.strip('"')
            if probe in wanted:
                assert probe not in out
                out[probe]=np.asarray([float(v.strip('"')) for v in b.rstrip().split("\t")])
            if len(out)==len(wanted): break
    assert set(out)==set(wanted) and all(len(x)==len(keys) for x in out.values())
    return keys,out

def annotation(p):
    found={}
    flat=set(sum(PROBES.values(),())+ERO)
    with gzip.open(p,"rt") as f:
        for l in f:
            t=l.rstrip().split("\t")
            if t[0] in flat:
                found[t[0]]=t[2]
    assert all(found[probe]==g for g,ps in PROBES.items() for probe in ps)
    assert all(found[p]=="ERO1A" for p in ERO)
    return found

def joined(rows,m,k,array):
    key_order,expr=m
    idx={x:i for i,x in enumerate(key_order)}
    ids=[x for x,v in rows.items()
         if (x if array else v["!Sample_title"]) in idx and "time" in v
         and v["metastasis"].lower() in ("yes","no")
         and (k or float(v["time"])>0)]
    ii=[idx[x if array else rows[x]["!Sample_title"]] for x in ids]
    t=np.array([float(rows[x]["time"]) for x in ids])
    e=np.array([rows[x]["metastasis"].lower()=="yes" for x in ids])
    table=(np.column_stack([np.median([expr[p][ii] for p in PROBES[g]],axis=0) for g in GENES])
           if array else np.column_stack([expr[g][ii] for g in GENES]))
    assert np.isfinite(table).all()
    return ids,t,e,table

def zscores(v):
    return (v-v.mean(axis=0))/v.std(axis=0,ddof=1)

def ipcw_auc(t,e,score,u):
    # Cumulative cases and dynamic controls; censor weights from this sample.
    ix=np.flatnonzero((t<=u)&e);j=np.flatnonzero(t>u)
    if not len(ix) or not len(j): return None
    ctimes=sorted(set(t[~e]));gleft=[]
    for i in ix:
        surv=1.
        for s in ctimes:
            if s>=t[i]: break
            surv*=1-np.count_nonzero((t==s)&(~e))/np.count_nonzero(t>=s)
        gleft.append(surv)
    dif=score[ix,None]-score[j]
    within=np.mean((dif>0)+.5*(dif==0),axis=1)
    return float(np.average(within,weights=1/np.array(gleft)))

def harrell(t,e,scores):
    dy=scores[:,None]-scores
    pair=e[:,None]&(t[:,None]<t)
    return float(((dy[pair]>0)+.5*(dy[pair]==0)).mean())

def scores_fixed(g,data,x):
    out={}
    ind={}
    for k,(ids,t,e,m) in data.items():
        s=zscore_mode(x,m)@BETA
        out[k]={"n":len(ids),"events":int(sum(e)),
            "harrell_c_strict_unequal_event_times":harrell(t,e,s),
            "auc_1_3_5_IPCW":[ipcw_auc(t,e,s,u) for u in (1,3,5)]}
        ind[k]=dict(zip(ids,s))
    a,b,c=g.values()
    title={v["!Sample_title"]:k for k,v in c.items()}
    ab={k:q.group(1) for k,v in b.items() if (q:=re.fullmatch(r"Reanalysis of (GSM\d+)",v.get("!Sample_description","")))
        and k in ind[B] and q.group(1) in ind[A]}
    bc={k:title[v["paired rna-seq"]] for k,v in b.items() if v["paired rna-seq"] in title
        and k in ind[B] and title[v["paired rna-seq"]] in ind[C]}
    out["matched_score_spearman"]={
        "A_B":{"n":len(ab),"rho":float(spearmanr([ind[A][a] for a in ab.values()],[ind[B][b] for b in ab]).statistic)},
        "B_C":{"n":len(bc),"rho":float(spearmanr([ind[B][b] for b in bc],[ind[C][c] for c in bc.values()]).statistic)}}
    # Common rank scale is empirical within each series and is label-free.
    # To retain more recent array annotation when records are linked, keep B.
    pooled={}
    linked_a,linked_c=set(ab.values()),set(bc.values())
    for spec,kps in {
        "all_724_observations":{A:set(),B:set(),C:set()},
        "groups_keep_B":{A:linked_a,B:set(),C:linked_c},
        "groups_keep_earlier_A_then_B":{A:set(),B:set(ab),C:linked_c},
    }.items():
        u=[];v=[];w=[]
        for k,(ids,t,e,m) in data.items():
            s=rankdata([ind[k][z] for z in ids])/(len(ids)+1)
            mask=np.array([i not in kps[k] for i in ids])
            u.extend(t[mask]);v.extend(e[mask]);w.extend(s[mask])
        t,e,s=map(np.asarray,(u,v,w))
        pooled[spec]={"n":len(t),"events":int(sum(e)),
                      "ipcw_auc":[ipcw_auc(t,e,s,x) for x in (1,3,5)],
                      "harrell_c":harrell(t,e,s)}
    return {"by_cohort":out,"rank_normalized_pooled_sensitivity":pooled}

def zscore_mode(mode,m):
    return zscores(m) if mode=="within_cohort_z_score" else m

def fit_cox(t,e,m,stratum=None):
    m=np.asarray(m,dtype=float)
    if m.ndim==1:m=m[:,None]
    cols=m.shape[1]
    if stratum is None: stratum=np.zeros(len(t))
    groups=[]
    for v in sorted(set(stratum)):
        mask=stratum==v
        tt,ee,mm=t[mask],e[mask],m[mask]
        for s in set(tt[ee]):
            event=(tt==s)&ee; risk=tt>=s
            groups.append((mm[risk],mm[event]))
    def joint(b,full=False):
        value=0.;grad=np.zeros(cols);hess=np.zeros((cols,cols))
        for x,y in groups:
            Er=np.exp(x@b);Ee=np.exp(y@b)
            d=len(y)
            sec_x=(x.T*Er)@x;sec_y=(y.T*Ee)@y
            value-=np.sum(y@b);grad-=y.sum(axis=0)
            wx,wy=Er@x,Ee@y
            sx,sy=Er.sum(),Ee.sum()
            for j in range(d):
                f=j/d;den=sx-f*sy; q=(wx-f*wy)/den
                value+=np.log(den);grad+=q
                hess+=(sec_x-f*sec_y)/den-np.outer(q,q)
        return (value,grad,hess) if full else (value,grad)
    res=minimize(joint,np.zeros(cols),jac=True,method="BFGS",options={"gtol":1e-7})
    _,g,h=joint(res.x,True)
    assert max(abs(g))<1e-4
    b=res.x[0];se=float(np.sqrt(np.linalg.inv(h)[0,0]))
    return {"n":len(t),"events":int(sum(e)),"HR":[float(x) for x in np.exp([b,b-norm.ppf(.975)*se,b+norm.ppf(.975)*se])],
            "p":float(2*norm.sf(abs(b/se)))}

def ero(rows,matrix):
    ids,expr=matrix
    ip={k:i for i,k in enumerate(ids)}
    use=[k for k,v in rows.items() if float(v["time"])>0]
    t=np.array([float(rows[k]["time"]) for k in use])
    e=np.array([rows[k]["metastasis"].lower()=="yes" for k in use])
    c=np.array([int(rows[k]["cinsarc"]=="C2") for k in use])
    h=np.array([rows[k]["!Sample_source_name_ch1"] for k in use])
    e_models={}
    for p in ERO:
        z=zscores(expr[p][[ip[k] for k in use]])
        m=np.column_stack((z,c))
        e_models[p]={
            "expression_mean_all":float(np.mean(expr[p])),
            "expression_mean_positive_time":float(np.mean(expr[p][[ip[k] for k in use]])),
            "univariate":fit_cox(t,e,z),"cinsarc_adjusted":fit_cox(t,e,m),
            "cinsarc_adjusted_histology_stratified":fit_cox(t,e,m,h),
            "public_source_name_counts":dict(Counter(h)),
        }
    return e_models

def regular(d):
    if isinstance(d,dict):return {k:regular(v) for k,v in d.items()}
    if isinstance(d,list):return [regular(v) for v in d]
    if isinstance(d,float):return round(d,9)
    return d

def main():
    p=argparse.ArgumentParser();p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--offline",action="store_true");args=p.parse_args()
    args.cache.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch,[(n,u,args.cache,args.offline) for n,u in URLS.items()]))
    g={k:meta(args.cache/(k+"-brief.soft")) for k in (A,B,C)}
    wanted=set(sum(PROBES.values(),()))
    raw={}
    raw[A]=getmatrix(args.cache/"a-matrix.gz",wanted,True)
    raw[B]=getmatrix(args.cache/"b-matrix.gz",wanted|set(ERO),True)
    raw[C]=getmatrix(args.cache/"c-matrix.gz",set(GENES),False)
    data={k:joined(g[k],raw[k],k==B,k!=C) for k in (A,B,C)}
    assert [len(data[k][0]) for k in (A,B,C)]==[289,312,123]
    out={
        "platform_annotation":annotation(args.cache/"gpl570-annot.gz"),
        "RRSM_audit_score_coefficients":dict(zip(GENES,[float(z) for z in BETA])),
        "RRSM_within_cohort_z_score":scores_fixed(g,data,"within_cohort_z_score"),
        "RRSM_public_units":scores_fixed(g,data,"unscaled_public_units"),
        "ERO1A_controls":ero(g[B],raw[B]),
    }
    print(json.dumps(regular(out),ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False))
if __name__=="__main__":
    main()
