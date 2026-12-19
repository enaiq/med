#!/usr/bin/env python3
"""Verify aggregate cohort comparisons directly from the publication ZIP."""
import argparse
import collections
import itertools
import io
import json
import hashlib
from pathlib import Path
import tempfile
from urllib.request import Request,urlopen
from zipfile import ZipFile

import numpy as np
import openpyxl
from scipy.optimize import minimize
from scipy.stats import chi2,norm

def download_or_local(folder, spec):
    p=folder/spec["name"]
    if not p.exists():
        with urlopen(Request(spec["url"],headers={"User-Agent":"Python research reproducibility auditor"}),timeout=100) as r, p.open("wb") as f:
            while block:=r.read(1<<20):
                f.write(block)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==spec["sha256"],p
    return p

def worksheets(archive,k):
    h={1:3,5:2,8:3}[k]
    fn=f"Table S{k}-done.xlsx"
    raw=archive.read(fn)
    with io.BytesIO(raw) as fp:
        w=openpyxl.load_workbook(fp,read_only=True,data_only=True)
        rows=list(w.active.values)
        w.close()
    return rows[h-1], [r for r in rows[h:] if r[0] is not None],hashlib.sha256(raw).hexdigest()

def data(rs,a,b,c):
 return np.array([r[a] for r in rs],float), np.array([r[b] for r in rs],bool), np.array([r[c] for r in rs])

def lr(t,e,g):
 levels=np.unique(g)
 X=np.stack([g==z for z in levels]).T.astype(float)
 times=np.unique(t[e])
 R=times[:,None]<=t
 D=(times[:,None]==t)&e
 n=R.sum(1);d=D.sum(1)
 N=R@X; E=D@X
 W=np.divide(N,n[:,None])
 u=(E-W*d[:,None]).sum(0)
 V=sum((di*((ni-di)/max(ni-1,1))*(np.diag(w)-np.outer(w,w)) for di,ni,w in zip(d,n,W)),start=np.zeros((len(levels),len(levels))))
 stat=u[:-1]@np.linalg.pinv(V[:-1,:-1])@u[:-1]
 return chi2.sf(stat,len(levels)-1),stat

def risk(t,grid,clip=False):
 return [int(sum(t>=min(x,max(t)) if clip else t>=x)) for x in grid]

def km(t,e,g,grid):
 out={}
 for a in np.unique(g):
  z=g==a; tt=t[z]; ee=e[z]
  ev=np.unique(tt[ee])
  m=(ev[:,None]<=tt).sum(1);d=((ev[:,None]==tt)&ee).sum(1)
  out[a]=[*risk(tt,grid),
   [round(float(np.prod(1-d[ev<=b]/m[ev<=b])),6) for b in grid]]
 return out

def cmp(t,e,v,w):
 return lr(np.r_[t,v],np.r_[e,w],np.r_[np.repeat(0,len(t)),np.repeat(1,len(v))])
def risk_data(t, e):
    times = np.unique(t[e])
    r = (times[:, None] <= t)
    d = (times[:, None] == t) & e
    return r, d

def cox(t, e, x, ties="efron"):
    x = np.asarray(x, float).reshape(len(t), -1)
    r, d = risk_data(t, e)
    D = d.sum(axis=1)
    j = np.repeat(np.arange(len(D)), D)
    counts = np.cumsum(D) - D
    frac = (np.arange(len(j)) - np.repeat(counts, D)) / np.repeat(D, D)
    if ties == "breslow":
        frac[:] = 0
    w_mask = r[j].astype(float) - frac[:, None] * d[j]
    observed = (x * e[:, None]).sum(axis=0)
    def values(beta):
        w = np.exp(x @ beta)
        P = w_mask * w[None, :]
        S = P.sum(axis=1)
        P /= S[:, None]
        Ex = P @ x
        ll = np.dot(observed, beta) - np.log(S).sum()
        gr = observed - Ex.sum(axis=0)
        H = x.T @ (x * P.sum(axis=0)[:, None]) - Ex.T @ Ex
        return ll, gr, H
    opt = minimize(lambda b: -values(b)[0], np.zeros(x.shape[1]), jac=lambda b: -values(b)[1], hess=lambda b: values(b)[2], method="trust-exact", options={"gtol": 1e-8})
    ll, gr, H = values(opt.x)
    assert np.max(np.abs(gr)) < 1e-5, np.max(np.abs(gr))
    se = np.sqrt(np.diag(np.linalg.inv(H)))
    result = []
    for b, s in zip(opt.x, se):
        result.append(dict(hr=float(np.exp(b)),
                           ci=np.exp([b - norm.ppf(.975)*s, b + norm.ppf(.975)*s]).tolist(),
                           se=float(s), p=float(2*norm.sf(abs(b/s)))))
    return result, float(ll)

def compare_stage(a,t,e,g):
    valg=np.asarray([r[11] for r in a])
    T=np.asarray([r[12] for r in a],object)
    A=np.column_stack([g=="S-II",g=="S-III",valg=="LS-SCLC",T==2,T==3,T==4,
        [r[4]==1 for r in a],[r[7]==1 for r in a],[r[9]==1 for r in a],[r[8]==1 for r in a],
        [r[13]==1 for r in a],[r[5]=="Male" for r in a],[r[6]>=60 for r in a]])
    names=["cluster_II_vs_I","cluster_III_vs_I","valg_limited_vs_extensive","tnm_2_vs_1","tnm_3_vs_1",
           "tnm_IV_column","chemotherapy","radiotherapy","smoking","lymph_node","cardiovascular","male","age_ge_60"]
    ok=(T!="#N/A") & np.array([r[9]!="#N/A" for r in a])
    assert np.array_equal(valg[T!="#N/A"]=="ES-SCLC",T[T!="#N/A"]==4)
    labels1=[n for i,n in enumerate(names) if i!=5]
    labels2=[n for i,n in enumerate(names) if i!=2]
    fit1,ll1=cox(t[ok],e[ok],np.delete(A[ok],5,axis=1))
    fit2,ll2=cox(t[ok],e[ok],np.delete(A[ok],2,axis=1))
    r1=dict(zip(labels1,fit1));r2=dict(zip(labels2,fit2))
    assert abs(ll1-ll2)<1e-10
    assert abs(r1["cluster_III_vs_I"]["hr"] - r2["cluster_III_vs_I"]["hr"])<1e-5
    return {"n_known_TNM":int((T!="#N/A").sum()),"known_TNM_IV_and_VALG_extensive":int((T==4).sum()),
            "n_complete":int(ok.sum()), "complete_events":int(e[ok].sum()),
            "n_columns_with_intercept_including_both_stage_codings":int(A.shape[1]+1),
            "rank_including_both_stage_codings_and_intercept":int(np.linalg.matrix_rank(np.column_stack([np.ones(int(ok.sum())),A[ok]]))),
            "keep_VALG_drop_TNM_IV":r1,"keep_TNM_IV_drop_VALG":r2,"loglik":[ll1,ll2],
            "keep_VALG_AIC":2*len(r1)-2*ll1,
            "reverse_HR_I_vs_III":1/r1["cluster_III_vs_I"]["hr"],"original_figure_reference_and_hr": ["S-I","S-III",4.73]}

def pair_lr(t,e,g,x,y,mask=None):
    keep=np.isin(g,[x,y]) if mask is None else np.isin(g,[x,y]) & mask
    return float(lr(t[keep],e[keep],g[keep])[0])

def no_ici_deaths_sensitivity(z, n, dt,de,vt,ve):
    no=np.zeros(len(z),dtype=bool)
    baseline=(float(cmp(z,no,dt,de)[0]),float(cmp(z,no,vt,ve)[0]))
    # Hold each recorded time fixed and relabel only its event indicator in hypothetical perturbations.
    results={}
    for k in [1,2]:
        prs=[]
        for idx in itertools.combinations(range(len(z)),k):
            e=no.copy(); e[list(idx)]=True
            prs.append([float(cmp(z,e,dt,de)[0]),float(cmp(z,e,vt,ve)[0])])
        P=np.array(prs)
        results[str(k)]={"assignments":len(prs),"P_ranges":[[float(P[:,j].min()),float(P[:,j].max())] for j in range(2)],
                         "P_ge_0_05":[int(np.sum(P[:,j]>=.05)) for j in range(2)]}
    return {"zero_events":list(baseline),"perturbation_at_recorded_times":results}

def run(archive):
    h1,a,s1=worksheets(archive,1);h5,b,s5=worksheets(archive,5);h8,c,s8=worksheets(archive,8)
    assert [len(a),len(b),len(c)]==[75,52,52]
    assert tuple(h1[i] for i in [1,2,3,4,11,12,16])==("Proteome_fno_T","OS_time","OS_status","Chemotherapy_status","VALG_stage","TNM_stage","Cluster")
    assert tuple(h5[i] for i in [0,1,2,4,6])==("MEI_sRP","OS_status","OS_time_day","OS_time (years)","Pred_cluster")
    assert tuple(h8[i] for i in [3,4,8,9,11,14,15,18,19])==("Initial diagnosis time","Chemotherapy time","IO time","IO PD status","IM PFS","Last time to reexamination in the hospital","IO LINE","Pred_cluster","At least OS")
    assert not any("status" in str(v).lower() and ("os" in str(v).lower().split() or "death" in str(v).lower()) for v in h8)
    t,e,g=data(a,2,3,16); tv,ev,gv=data(b,4,1,6); tp,ep,gp=data(c,11,9,18)
    assert np.max(abs(t*365-np.rint(t*365)))<1e-8
    assert np.max(abs(tv*365-np.asarray([r[2] for r in b])))<1e-8
    ts8=np.array([r[19] for r in c],float)
    diag=np.array([(r[14]-r[3]).days for r in c])
    chemo=np.array([(r[14]-r[4]).days for r in c])
    treat=np.array([(r[14]-r[8]).days for r in c])
    entry=np.array([(r[8]-r[3]).days for r in c])
    delta=np.array([(r[8]-r[4]).days for r in c])
    assert np.array_equal(ts8,diag)
    assert np.array_equal(diag,entry+treat)
    assert np.array_equal(chemo,np.array([r[16] for r in c]))
    assert len(set(r[1] for r in a))==75 and len(set(r[0] for r in b))==52 and len(set(r[2] for r in c))==52
    u0={str(r[1]).strip().upper() for r in a};u1={str(r[0]).strip().upper() for r in b};u2={str(r[2]).strip().upper() for r in c}
    tl=np.array([r[15] for r in c])
    i,d,v=(gp=="C2"),(g=="S-II"),(gv=="S-II")
    dt,de=t[d],e[d];vt,ve=tv[v],ev[v]
    no=np.zeros(int(i.sum()),dtype=bool)
    axis=[0,2,4,6,8]
    res={"supplement_xlsx_SHA256":{"S1":s1,"S5":s5,"S8":s8},
         "published_figure_transcriptions": {
             "Fig2b_risk_SII_0_2_4_6_8":[20,12,7,3,0],
             "Fig2d_risk_SII_0_1_2_3_4_5":[34,18,5,0,0,0],
             "Fig4d_risk_0_2_4_6_8":{"ICI":[13,4,1,1,1],"discovery":[20,12,7,4,1],"validation":[34,5,1,1,1]},
             "Fig4d_P_ICI_vs_discovery_and_validation":[".03","<.0001"],
             "Fig4b_first_line_n_I_II_III":[14,11,12],
             "Fig4b_P_SII_vs_I_and_III":[.056,.038],
             "text_validation_2yr_survival_percent_SI_II_III":[37.5,14.7,0.],
         },
         "total": {"S1_n_events":[len(a),int(e.sum())],"S5_n_events":[len(b),int(ev.sum())],
                   "S8_n_PD_events_and_status_header":[len(c),int(ep.sum()),h8[9]],
                   "source_literal_sample_key_intersections":[len(u0&u1),len(u0&u2),len(u1&u2)]},
         "Figure_2_B_discovery": {"P":float(lr(t,e,g)[0]),"KM":km(t,e,g,axis)},
         "Figure_2_D_validation":{
             "P":float(lr(tv,ev,gv)[0]),"KM":km(tv,ev,gv,[0,1,2,3,4,5]),
             "total_KM":km(tv,ev,np.repeat("total",len(tv)),[0,1,2,3,4,5]),
         },
         "Figure_4D_source_and_clock":{
             "exact_diagnosis_to_last_visits_count":int((ts8==diag).sum()),
             "S8_days_range":[int(diag.min()),int(diag.max())],
             "SII_max_recorded_years":{"ICI":float(max(diag[i])/365),"discovery":float(max(dt)),"validation":float(max(vt))},
             "SII_OS_from_ICI_start_recorded_max_days":int(max(treat[i])),
             "initial_diagnosis_to_ICI_positive_count":int(sum(entry>0)),
             "initial_diagnosis_to_ICI_days_range":[int(entry.min()),int(entry.max())],
             "SII_initial_diagnosis_to_ICI_positive_count":int(sum(entry[i]>0)),
             "PD_is_event_count_in_SII":int(ep[i].sum()),
             "ICIs_string_status_headers":[str(col) for col in h8 if "status" in str(col).lower()],
             "OS_status_header_count_in_S8":0,
             "time_or_event_sensitivity":{},
             "ranks_standard_or_last_at_risk_carry":{},
         },
         "Figure_4b_and_c_PFS_line_S8_replay":{},
         "Figure_S3_cox":compare_stage(a,t,e,g),
         "Figure_2C_TNM_II_III_chemo":{},
    }
    for key,times in [("diagnosis_At_least_OS",ts8),("first_chemo",chemo),("first_ICI",treat),("ICI_PFS_duration",tp)]:
        z=times[i]/365
        target=res["Figure_4D_source_and_clock"]["time_or_event_sensitivity"]
        target[key]={"P_all_right_censored":[float(cmp(z,no,dt,de)[0]),float(cmp(z,no,vt,ve)[0])],
                     "P_PD_status_substituted_not_OS":[float(cmp(z,ep[i],dt,de)[0]),float(cmp(z,ep[i],vt,ve)[0])],
                     "n_risk_at_0_2_4_6_8":risk(z,axis),"KM_all_right_censored":km(z,no,np.repeat("SII",len(z)),axis)}
    for key,z in [("ICI",ts8[i]/365),("discovery",dt),("validation",vt)]:
        res["Figure_4D_source_and_clock"]["ranks_standard_or_last_at_risk_carry"][key]=[risk(z,axis),risk(z,axis,clip=True)]
    res["Figure_4D_source_and_clock"]["mortality_indicator_sensitivity"]=no_ici_deaths_sensitivity(ts8[i]/365,no,dt,de,vt,ve)
    for name,w in [("code_1",tl==1),("code_1_or_1p5",tl<=1.5),("code_2",tl==2)]:
        sub=collections.Counter(gp[w])
        res["Figure_4b_and_c_PFS_line_S8_replay"][name]={
           "subgroups":[int(sub[z]) for z in ["C1","C2","C3"]],
           "P_global_3_group":float(lr(tp[w],ep[w],gp[w])[0]),
           "P_II_vs_I_and_III":[pair_lr(tp,ep,gp,"C2","C1",w),pair_lr(tp,ep,gp,"C2","C3",w)],
           "risk_0_200_400_600_800":{k:risk(tp[w & (gp==k)],[0,200,400,600,800]) for k in ["C1","C2","C3"]},
        }
    res["Figure_4b_and_c_PFS_line_S8_replay"]["days_between_chemo_and_IO_by_code"]={}
    for z in [1,1.5,2]:
        q=delta[tl==z]
        res["Figure_4b_and_c_PFS_line_S8_replay"]["days_between_chemo_and_IO_by_code"][str(z)]={
          "n":len(q),"days_range":[int(q.min()),int(q.max())],"same_day":int(sum(q==0))}
    T=np.asarray([r[12] for r in a],object)
    q=np.array([r[4] for r in a])
    for stage_grp in ["S-I","S-II","S-III"]:
        keep=np.isin(T,[2,3]) & (g==stage_grp)
        res["Figure_2C_TNM_II_III_chemo"][stage_grp]={
           "n_therapy_no_and_yes":[int(sum(keep & (q==j))) for j in [0,1]],
           "death_therapy_no_and_yes":[int(sum(keep & (q==j) & e)) for j in [0,1]],
           "P":float(lr(t[keep],e[keep],q[keep])[0]),
        }
    assert res["Figure_2_D_validation"]["KM"]["S-II"][:6]==res["published_figure_transcriptions"]["Fig2d_risk_SII_0_1_2_3_4_5"]
    assert [round(z,3) for z in res["Figure_4b_and_c_PFS_line_S8_replay"]["code_1_or_1p5"]["P_II_vs_I_and_III"]]==[.056,.038]
    assert res["Figure_4b_and_c_PFS_line_S8_replay"]["code_1_or_1p5"]["subgroups"]==[14,11,12]
    return res

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    a=p.parse_args()
    spec=json.loads(Path(__file__).with_name("sources.json").read_text())["frozen_files"]
    with tempfile.TemporaryDirectory(prefix="sclc-ici-audit-") as tmp:
        dr=a.source_dir or Path(tmp)
        f=download_or_local(dr,spec["supplement"])
        if a.source_dir:
            for k,s in spec.items():
                if k!="supplement" and (dr/s["name"]).is_file():
                    download_or_local(dr,s)
        with ZipFile(f) as z:
            res=run(z)
        print(json.dumps(res,ensure_ascii=False,indent=2))
if __name__=="__main__":
    main()
