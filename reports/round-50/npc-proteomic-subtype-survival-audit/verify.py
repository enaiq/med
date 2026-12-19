#!/usr/bin/env python3
"""Replay published NPC subtype endpoints and H-score checks from open source workbooks."""
import argparse
import collections
import itertools
import functools
import hashlib
from pathlib import Path
import json
import tempfile
from urllib.request import Request,urlopen
import numpy as np
import openpyxl
from scipy.stats import chi2,mannwhitneyu,norm
from scipy.optimize import minimize

def lr(t,e,g):
 t=np.asarray(t,float);e=np.asarray(e,bool); g=np.asarray(g,bool)
 times=np.unique(t[e]);r=times[:,None]<=t;d=(times[:,None]==t)&e
 n=r.sum(1);D=d.sum(1);x=(r*g).sum(1)
 O=(d*g).sum();E=np.dot(D/n,x)
 var=np.sum(D*x*(n-x)/(n*n)*((n-D)/np.maximum(n-1,1)))
 return float(chi2.sf((O-E)**2/var,1))
def rt(t,e,points):
 return [int(sum(t>=k)) for k in points]
def cf(t,e,X):
 t=np.asarray(t,float);e=np.asarray(e,bool);x=np.asarray(X,float).reshape(len(t),-1)
 T=np.unique(t[e]);risk=T[:,None]<=t;death=(T[:,None]==t)&e
 D=death.sum(1);j=np.repeat(np.arange(len(D)),D)
 f=(np.arange(len(j))-(np.cumsum(D)-D)[j])/D[j]
 mask=risk[j]-f[:,None]*death[j]
 obs=(x*e[:,None]).sum(0)
 def fun(b):
  W=mask*np.exp(x@b)[None,:];S=W.sum(1);W/=S[:,None]
  ex=W@x; ll=obs@b-np.log(S).sum();u=obs-ex.sum(0);h=x.T@(x*W.sum(0)[:,None])-ex.T@ex
  return ll,u,h
 a=minimize(lambda b:-fun(b)[0],np.zeros(x.shape[1]),jac=lambda b:-fun(b)[1],hess=lambda b:fun(b)[2],method='trust-exact',options={'gtol':1e-8})
 b=a.x;l,grad,H=fun(b);s=np.sqrt(np.diag(np.linalg.inv(H)))
 return [(float(np.exp(q)),[float(n) for n in np.exp([q-1.96*w,q+1.96*w])],float(2*norm.sf(abs(q/w)))) for q,w in zip(b,s)]
def adj(x):
 t,e,g,A,G,M=x
 xx=np.column_stack([g,A,G,M]);assert len(t)==len(e)
 return cf(t,e,xx)

GRID=np.arange(0,51,10)
PRINTED={
 "discovery_OS":{"risk":[[55,53,53,52,40,0],[22,20,19,17,15,0]],"P":.0018,"P_digits":4},
 "discovery_PFS":{"risk":[[49,44,41,38,30,0],[22,19,17,14,11,0]],"P":.034,"P_digits":3},
 "external_OS":{"risk":[[57,57,57,57,57,0],[32,32,32,32,30,0]],"P":.057,"P_digits":3},
 "external_PFS":{"risk":[[57,57,56,53,51,0],[32,32,31,28,21,0]],"P":.0047,"P_digits":4},
}
def fetch(src,spec):
    p=src/spec["name"]
    if not p.exists():
        req=Request(spec["url"],headers={"User-Agent":"Python research reproducibility auditor"})
        with urlopen(req,timeout=100) as r, p.open("wb") as f:
            while block:=r.read(1<<20):
                f.write(block)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==spec["sha256"],p
    return p

def exact_rows(book,nm):
    row=list(book[nm].values)
    return row[0],[r for r in row[1:] if r[0] is not None]

def risk(T,G):
    return np.asarray([(T[G==z,None]>=GRID).sum(axis=0) for z in [False,True]])

def administrative(T,E,cap,endpoint_inclusive):
    return np.minimum(T,cap), E & (T<=cap if endpoint_inclusive else T<cap)

def covariates(E, S):
    v=[int(r[6]) for r in S];g=[r[5]=="Man" for r in S];s=[r[4] in ["III","IVA"] for r in S]
    return np.column_stack([(np.array(v)-np.mean(v))/10,g,s])

def discovery_enum(T,E,G,ids,name):
    known=np.isin(E,["yes","no"])
    old_x=T[known];old_e=E[known]=="yes";old_g=G[known]
    unknown=np.flatnonzero(~known)
    goal=np.asarray(PRINTED[name]["risk"])
    counts=goal[:,0]-risk(old_x,old_g)[:,0]
    out={"needed_unknown_timed_records_by_subtype":[int(k) for k in counts],
         "n_numeric_t_unknown_status_by_subtype":[int(sum(G[unknown]==z)) for z in [False,True]],
         "all_reported_risk_cell_matches":0,"matches_risk_and_reported_rounded_P":0,
         "exact_risk_matches_at_strict_month_48":0,"both_matches_at_strict_month_48":0,
         "n_total_candidates":0}
    all_ps=[];strict_ps=[];p_matches=set();risk_sets=set();good_x=None
    strict_profiles=collections.Counter()
    for a,b in itertools.product(*[list(itertools.combinations(unknown[G[unknown]==z],int(counts[i])))
                                   for i,z in enumerate([False,True])]):
        chosen=np.array([*a,*b],int)
        x=np.r_[old_x,T[chosen]]
        g=np.r_[old_g,G[chosen]]
        for assigned in itertools.product([False,True],repeat=len(chosen)):
            stuff=np.r_[old_e,assigned]
            for horizon in [None,47,48,49]:
                for incl in ([False,True] if horizon is not None else [False]):
                    t,e=administrative(x,stuff,horizon,incl) if horizon is not None else (x,stuff)
                    out["n_total_candidates"]+=1
                    if not np.array_equal(risk(t,g),goal):
                        continue
                    result=lr(t,e,g)
                    out["all_reported_risk_cell_matches"]+=1
                    all_ps.append(result);risk_sets.add(tuple(chosen.tolist()))
                    hit=round(result,PRINTED[name]["P_digits"])==PRINTED[name]["P"]
                    if hit:
                        p_matches.add(tuple(chosen.tolist()))
                        out["matches_risk_and_reported_rounded_P"]+=1
                    if horizon==48 and not incl:
                        out["exact_risk_matches_at_strict_month_48"]+=1
                        strict_ps.append(result)
                        if hit:
                            out["both_matches_at_strict_month_48"]+=1
                            kept_unknown_events=int(sum(e[len(old_e):]))
                            strict_profiles[(int(sum(e)),kept_unknown_events)]+=1
                            if good_x is None:good_x=[result,int(sum(e)),kept_unknown_events]
    out["distinct_subsets_matching_risk"]=len(risk_sets)
    out["distinct_subsets_matching_both"]=len(p_matches)
    out["P_range_matching_risk"]=[float(min(all_ps)),float(max(all_ps))]
    out["P_range_matching_risk_at_strict_48"]=[float(min(strict_ps)),float(max(strict_ps))]
    out["strict_48_matching_both_course_profiles_total_events_and_added_events"]=[
        {"total_events":k[0],"added_within_horizon_events":k[1],"matches":v} for k,v in sorted(strict_profiles.items())]
    out["first_matching_example_P_events_and_added_events"] = good_x
    out["complete_status_P_at_same_strict_48_cut"] = lr(*administrative(old_x,old_e,48,False),old_g)
    return out

@functools.lru_cache(None)
def block_splits(a,b):
    if a+b==0:return ((),)
    return tuple(((x,y),)+t for x in range(a+1) for y in range(b+1) if x+y
                 for t in block_splits(a-x,b-y))

def tied_bound(T,E,G):
    # Administrative censorings share elapsed time 48 and follow all observed progression in the last bucket.
    assert np.unique(T[~E]).tolist()==[48.]
    tcount=sorted((float(t),int(sum((T==t)&E&(~G))),int(sum((T==t)&E&G))) for t in np.unique(T[E]))
    blo=[]
    n1=int(sum(~G));n2=int(sum(G))
    def increments(takes,a,b):
        u=v=0.
        for x,y in takes:
            n=a+b; d=x+y
            u+=y-d*b/n
            v+=d*(a*b)/(n*n)*(n-d)/max(n-1,1)
            a-=x;b-=y
        return u,v
    for t,a,b in tcount:
        z=block_splits(a,b)
        if len(z)>1:
            blo.append([increments(x,n1,n2) for x in z])
        else:
            blo.append([increments(z[0],n1,n2)])
        n1-=a;n2-=b
    ps=[float(chi2.sf(sum(q[0] for q in b)**2/sum(q[1] for q in b),1)) for b in itertools.product(*blo)]
    s=[]
    for ca in range(int(sum((~E)&(~G)))+1):
        for cb in range(int(sum((~E)&G))+1):
            ta=T.copy()
            ta[np.flatnonzero((~E)&(~G))[:ca]]=47.9
            ta[np.flatnonzero((~E)&G)[:cb]]=47.9
            s.append((lr(ta,E,G),ca,cb))
    nearest=min(s,key=lambda x:abs(x[0]-.0047))
    return {"common_48_censor_cut_n_event_tie_orders":len(ps),"common_48_censor_cut_P_range":[min(ps),max(ps)],
            "alternative_48_bucket_with_some_censor_earlier_P_range":[min(x[0] for x in s),max(x[0] for x in s)],
            "alternative_before_48_example":{"p":nearest[0],"n_S1_censor_before_last_events":nearest[1],"n_S2_censor_before_last_events":nearest[2]}}

def result(A, B):
    dbook=openpyxl.load_workbook(A,read_only=True,data_only=True); vbook=openpyxl.load_workbook(B,read_only=True,data_only=True)
    dhead,ad=exact_rows(dbook,"Clinical data")
    ghead,lab=exact_rows(vbook,"a. Molecular subtype")
    vhead,external=exact_rows(vbook,"j.Clinical information")
    hhead,sc=exact_rows(vbook,"k.H-score")
    assert dhead[14:18]==('Death_at_follow_up','Overall_survival_months','Progression_at_follow_up','Progression_free_survival_days')
    assert vhead[8:12]==dhead[14:18]
    assert hhead==("Number","ACTBL2","UNC13D")
    assert len(ad)==len(lab)==79 and len(external)==len(sc)==89
    gmap={r[0]:r[1] for r in lab}
    hmap={r[0]:r[1:] for r in sc}
    assert set(gmap)=={r[0] for r in ad}
    assert set(hmap)=={r[0] for r in external}
    def vec(rs,ti,ei,fn):
        a=[r for r in rs if isinstance(r[ti],(int,float))]
        return np.array([r[ti] for r in a],float),np.array([str(r[ei]).lower() for r in a]),np.array([fn(r)=="Subtype2" for r in a]),[r[0] for r in a]
    output={"figure_transcriptions":PRINTED,"curves":{}}
    for name,rs,ti,ei,fn in [
      ("discovery_OS",ad,15,14,lambda r:gmap[r[0]]),("discovery_PFS",ad,17,16,lambda r:gmap[r[0]]),
      ("external_OS",external,9,8,lambda r:r[7]),("external_PFS",external,11,10,lambda r:r[7])]:
        t,e,g,ids=vec(rs,ti,ei,fn)
        valid=np.isin(e,["yes","no"])
        x,ob,k=t[valid],e[valid]=="yes",g[valid]
        z={"known_status_numeric_time_n_by_subtype":[int(sum(k==u)) for u in [False,True]],
           "events_by_subtype":[int(sum(ob&(k==u))) for u in [False,True]],
           "P":lr(x,ob,k),"risk":risk(x,k).tolist(),
           "figure_risk_cells_matching_complete_cases":int(sum((risk(x,k)==np.array(PRINTED[name]["risk"])).flat)),
           "numeric_time_range":[float(min(x)),float(max(x))],"n_no_numeric_time":len(rs)-len(t)}
        if name.startswith("discovery"):
            z["conditional_discovery_reconstruction"]=discovery_enum(t,e,g,ids,name)
        if name=="external_PFS":
            z["conversion_days_to_months_30p4375_P"]=lr(x/30.4375,ob,k)
            z["conversion_days_to_months_30p4375_risk"]=risk(x/30.4375,k).tolist()
            z["tied_time_bounds"]=tied_bound(x,ob,k)
            z["censors_at_48"]=int(sum((~ob)&(x==48)))
            z["strict_event_before_48_P"]=lr(*administrative(x,ob,48,False),k)
            Xg=np.column_stack([k,covariates(ob,external)])
            z["age_per_decade_sex_and_stage_adjusted_first_HR_CI_P"]=cf(x,ob,Xg)[0]
        output["curves"][name]=z
    X=np.asarray([hmap[r[0]] for r in external],float)
    g=np.array([r[7]=="Subtype2" for r in external])
    assert not np.any(~np.isfinite(X))
    with np.errstate(divide="ignore",invalid="ignore"):
        l=np.log2(X)
        f=(l-l.mean(axis=0))/l.std(axis=0)
    output["external_H_score"]={}
    for j,m in enumerate(hhead[1:]):
        U,p=mannwhitneyu(X[g,j],X[~g,j],alternative="two-sided")
        output["external_H_score"][m]={
            "zero_count_by_predicted_subtype":[int(sum((X[:,j]==0)&(g==k))) for k in [False,True]],
            "negative_count":int(sum(X[:,j]<0)),
            "finite_plain_log2_values":int(sum(np.isfinite(l[:,j]))),
            "finite_plain_log2_zscore_values":int(sum(np.isfinite(f[:,j]))),
            "finite_log2_plus_one_values":int(sum(np.isfinite(np.log2(X[:,j]+1)))),
            "two_sided_Mann_Whitney_P_predicted_labels":float(p),
            "AUC_rank_from_same_input_against_model_labels":float(U/(sum(g)*sum(~g))),
        }
    assert all(output["curves"][k]["figure_risk_cells_matching_complete_cases"]==12 for k in ["external_OS","external_PFS"])
    assert round(output["curves"]["external_OS"]["P"],3)==.057
    assert all(output["curves"][k]["conditional_discovery_reconstruction"]["both_matches_at_strict_month_48"]>0 for k in ["discovery_OS","discovery_PFS"])
    return output

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    spec=json.loads(Path(__file__).with_name("sources.json").read_text())["frozen_files"]
    with tempfile.TemporaryDirectory(prefix="npc-protein-") as t:
        src=a.source_dir or Path(t)
        paths={k:fetch(src,v) for k,v in spec.items() if k in ["discovery","subtypes"] or (src/v["name"]).exists()}
        out=result(paths["discovery"],paths["subtypes"])
    print(json.dumps(out,ensure_ascii=False,indent=2))
