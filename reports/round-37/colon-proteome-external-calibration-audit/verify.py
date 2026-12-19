#!/usr/bin/env python3
"""Open-paper reanalysis: publish counts and model summaries, never row-level records."""
import argparse
import hashlib
import io
import json
import math
import re
import subprocess
import urllib.request
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import chi2_contingency, norm, rankdata

HERE = Path(__file__).resolve().parent
SOURCES = json.loads((HERE / "sources.json").read_text())["files"]
COLUMNS = ("PDP1", "ALR", "ENOG", "FYCO1", "STXB1", "ARH40", "RIMC1", "NPC2", "MTMR5")
UIDS = ("Q9P0J1", "P55789", "P09104", "Q9BQS8", "P61764", "Q8TER5", "A6NDU8", "P61916", "O95248")
PUBLISHED_SELECTED_COEFFICIENTS = {
    "Proteomic": (2.16, -.76, -.47, -.84, -.40, -.32, -.53, -.32, -.68, 1.00),
    "Combined": (6.02, -.75, -.77, -1.09, -.66, -.18, -.74, -.39, -.59, 1.24,
                 -.09, -1.89, -2.39, -1.51, .93, -1.17, -1.10, -1.67),
}

def source(name, local):
    row = SOURCES[name]
    if local:
        b = (local / row["filename"]).read_bytes()
    else:
        q = urllib.request.Request(row["url"], headers={"User-Agent": "Scientific reproducibility audit"})
        with urllib.request.urlopen(q,timeout=120) as r: b = r.read()
    assert hashlib.sha256(b).hexdigest() == row["sha256"], name
    return b

def excerpt(text, header):
    return next(x for x in text.split("\f") if x.lstrip().startswith(header))

def get_supp_tables(b):
    txt = subprocess.run(["pdftotext", "-layout", "-", "-"], input=b, check=True, capture_output=True).stdout.decode()
    assert "probability with a positive likelihood ratio (LR+) > 5" in txt
    assert "https://github.com/YuanLabZJU/crca-proteome" in txt
    s6 = excerpt(txt,"Supplementary Table 6. Performance of the three models")
    s7 = excerpt(txt,"Supplementary Table 7. Risk Stratification")
    s3 = next(x for x in txt.split("\f") if "N (survival time ≥ 5 years) = 180" in x)
    assert "N (survival time < 5 years) =50" in s3
    assert all(s in s6 for s in ("0.655", "0.748", "(0.575-0.735)", "(0.614-0.881)"))
    assert all(s in s7 for s in ("42 (25.8)", "121 (74.2)", "9 (13.4)", "58 (86.6)",
                                 "17 (41.5)", "24 (58.5)", "2 (11.8)", "15 (88.2)", "0.061", "0.059"))
    return s6

def design(x):
    return np.column_stack([np.ones(len(x)), x])

def fit(x,y,t):
    d = design(x)
    a, b = d[t], y[t].astype(float)
    def loss(v):
        z = a@v
        return np.sum(np.logaddexp(0,z)-b*z)
    def grad(v):
        z = a@v
        return a.T@(expit(z)-b)
    def hess(v):
        s=expit(a@v)
        return a.T@((s*(1-s))[:,None]*a)
    o = minimize(loss, np.zeros(d.shape[1]), jac=grad, hess=hess, method="trust-exact",
                 options={"gtol":1e-10,"maxiter":1000})
    assert np.max(np.abs(grad(o.x))) < 1e-5
    return o.x

def inverse_normal(r):
    return norm.ppf((rankdata(r,axis=0,method="average")-.5)/len(r))

def pred(x, b):
    return design(x)@b

def auc(y,s):
    # These dot products represent exact ties for identical design rows.
    z = s[y][:,None]-s[~y][None,:]
    eq = np.abs(z) < 1e-12
    joint = (z>1e-12) + .5*eq
    value = joint.mean()
    n1,n0 = joint.shape
    se = np.sqrt(joint.mean(1).var(ddof=1)/n1+joint.mean(0).var(ddof=1)/n0)
    return [round(float(x),9) for x in (value,value-norm.ppf(.975)*se,value+norm.ppf(.975)*se)]

def chi(tab):
    return round(float(chi2_contingency(tab,correction=True).pvalue),9)

def chemo_table(r,chemo,mask):
    return [[int(sum(mask&(r==k)&(chemo==c))) for c in (False,True)] for k in (False,True)]

def cut_interval(score, count):
    sr=sorted(score,reverse=True)
    assert sr[count]<sr[count-1]
    return sr[count],sr[count-1]

def conf(r,p,m):
    return dict(TP=int(sum(m&r&p)),TN=int(sum(m&~r&~p)),FP=int(sum(m&r&~p)),FN=int(sum(m&~r&p)))

def estimate_cut(s,p,m):
    for v in sorted(set(s[m])):
        c=conf(s>=v,p,m)
        t=c["TP"]/(c["TP"]+c["FN"])
        f=c["FP"]/(c["FP"]+c["TN"])
        if t > 5*f:
            return float(v),c

def main(local):
    assert source("figure",local).startswith(b"\xff\xd8")
    article=ET.fromstring(source("article",local))
    contents=" ".join("".join(p.itertext()) for p in article.findall(".//body//p"))
    assert "0.707" in contents and "0.786" in contents and "0.926" in contents
    supp_s6=get_supp_tables(source("methods",local))
    patients=pd.read_csv(io.BytesIO(source("follow_up",local))).set_index("PatientID")
    proteome=pd.read_csv(io.BytesIO(source("proteome",local)),index_col=0)
    assert patients.shape == (288,13) and proteome.shape == (8187,288) and patients.index.is_unique
    assert len(set(proteome.columns)&set(patients.index))==288
    # Strict equality fingerprint over all 8,187 cells and their missingness masks.
    raw_hashes=Counter(hashlib.sha256(np.ascontiguousarray(
        np.nan_to_num(proteome[c].to_numpy(dtype=float),nan=-1.0),dtype="<f8"
    ).tobytes()).hexdigest() for c in patients.index)
    assert (proteome.min(skipna=True)>0).all()
    raw = proteome.loc[[f"1/sp/{u}/{k}_HUMAN" for k,u in zip(COLUMNS,UIDS)],patients.index].to_numpy().T
    tr = patients.Hospital.eq("SAHZU").to_numpy()
    va = patients.Hospital.eq("XJH").to_numpy()
    assert (sum(tr),sum(va))==(230,58)
    y = patients.Survival_over_5years.eq("Yes").to_numpy()
    days = patients["Survival_time(Day)"].to_numpy()
    daylabel=days>=1825
    chemo = patients["Adjuvant chemotherapy"].eq("Yes").to_numpy()
    design_cl = np.column_stack([*(patients.Location.eq(x) for x in ("Left","Right","Sigmoideum","Transverse")),
                                  *(patients.Pathological_type.eq(x) for x in ("Mixed","Mucious adenocarcinoma")),
                                  patients.MSI_statu.eq("MSS"),patients.All_Stage.str.startswith("III")])
    age = design(np.column_stack([patients.Age,patients.Gender.eq("Female")]))
    # Pooled minimum plus per-cohort OLS and inverse-normal rank (one publication-matching reconstruction).
    imp=np.where(np.isnan(raw),.8*np.nanmin(raw,axis=0),raw)
    def cohort_step(m):
        res=imp[m]-age[m]@np.linalg.lstsq(age[m],imp[m],rcond=None)[0]
        return inverse_normal(res)
    z=np.zeros_like(imp)
    for m in (tr,va): z[m]=cohort_step(m)
    clinical=design_cl
    combined=np.column_stack((z,clinical))
    rep={}
    betas={}
    ys={"clinical":(y,design_cl),"protein":(y,z),"combined":(y,combined)}
    expected={"clinical":((.707,.630,.784),(.786,.661,.912)),
              "protein":((.872,.819,.926),(.789,.647,.932)),
              "combined":((.926,.888,.965),(.872,.760,.985))}
    for k, (lab,features) in ys.items():
        b=fit(features,lab,tr); betas[k]=b
        score=pred(features,b)
        vt=[auc(y[m],score[m]) for m in (tr,va)]
        assert np.allclose(np.round(vt,3),expected[k],atol=1e-12)
        rep[k]={"SAHZU":vt[0],"XJH":vt[1],"train_coefficients":np.round(b,7).tolist()}

    ic=np.nanmin(raw[tr],axis=0)
    iv=np.nanmin(raw[va],axis=0)
    imp_dev=np.where(np.isnan(raw),.8*ic,raw)
    rs=imp_dev-age@np.linalg.lstsq(age[tr],imp_dev[tr],rcond=None)[0]
    z_dev=np.zeros_like(rs)
    z_dev[tr]=inverse_normal(rs[tr])
    # Fit transform and model exclusively in the development cohort. One specimen at a time,
    # held-out columns can be ranked only against fixed training residuals.
    nt=int(sum(tr))
    for j in range(z_dev.shape[1]):
        ref=np.sort(rs[tr,j]); q=(np.searchsorted(ref,rs[va,j],"left")+np.searchsorted(ref,rs[va,j],"right"))/(2*nt)
        z_dev[va,j]=norm.ppf(np.clip(q,.5/nt,1-.5/nt))
    fixed={}
    for k,aa in [("protein",z_dev),("combined",np.column_stack([z_dev,design_cl]))]:
        bp=fit(aa,y,tr)
        orig = z if k=="protein" else combined
        printed = PUBLISHED_SELECTED_COEFFICIENTS["Proteomic" if k=="protein" else "Combined"]
        fixed[k]={"XJH":auc(y[va],pred(aa,bp)[va]),
                  "XJH_using_literal_printed_coefficients":auc(y[va],pred(aa,np.array(printed))[va]),
                  "XJH_batch_preprocessing_same_literal_coefficients":auc(y[va],pred(orig,np.array(printed))[va]),
                  "replay_coefficient_max_absolute_distance_from_printed":round(float(np.max(np.abs(betas[k]-printed))),7)}
    alt = pred(design_cl,fit(design_cl,daylabel,tr))
    alt_a={"SAHZU":auc(daylabel[tr],alt[tr]),"XJH":auc(daylabel[va],alt[va])}
    assert round(alt_a["SAHZU"][0],3)==.655

    risk = expit(-pred(combined,betas["combined"]))
    ct, cv = cut_interval(risk[tr],67),cut_interval(risk[va],17)
    common=(max(ct[0],cv[0]),min(ct[1],cv[1]))
    assert common[0]<common[1]
    mid=mean2(common)
    risk_membership=risk>=mid
    train_lr, train_cm=estimate_cut(risk,~y,tr)
    pub_s7={"SAHZU":[[42,121],[9,58]],"XJH":[[17,24],[2,15]]}
    reconstructed_s7={k:chemo_table(risk_membership,chemo,m) for k,m in (("SAHZU",tr),("XJH",va))}
    assert reconstructed_s7=={"SAHZU":[[42,121],[9,58]],"XJH":[[32,9],[3,14]]}
    lower_min = iv<ic
    min_affected = np.isnan(raw)&lower_min[None,:]
    out_range={}
    for k,m in (("SAHZU",tr),("XJH",va)):
        out_range[k]={"N":int(sum(m)), "Y_label_yes":int(sum(m&y)), "Y_label_no":int(sum(m&~y)),
                      "Y_yes_but_days_less_than_1825":int(sum(m&y&~daylabel)),
                      "Y_no_but_days_at_least_1825":int(sum(m&~y&daylabel)),
                      "chemotherapy_raw_yes":int(sum(m&chemo)), "chemotherapy_raw_no":int(sum(m&~chemo))}
    # Influence experiment: remove one other held-out record while freezing trained model
    # weights and pooled minima. Probe only aggregation, never output single-subject deltas.
    deltas=[]; flipped=altered=0
    for index in np.flatnonzero(va):
        m=va.copy();m[index]=False
        rr=expit(-pred(np.column_stack([cohort_step(m),design_cl[m]]),betas["combined"]))
        delta=np.abs(rr-risk[m])
        deltas.append(max(delta))
        flipped+=int(sum((rr>=mid)!=(risk[m]>=mid)))
        altered+=int(sum(delta>1e-6))

    counts={}
    # Finite-grid check for Table S6. Printed sensitivity uses the minority group's
    # denominator while PPV/NPV may use the reverse convention; test both match sets.
    lines=[l for l in supp_s6.splitlines() if re.match("^(Sensitivity|Specificity|PPV|NPV|Accuracy)",l)]
    tbl={}
    for l in lines:
        k,*v=l.split()
        tbl[k]=v
    for j in range(6):
        mask=tr if j%2==0 else va
        pos=int(sum(mask&y)); neg=int(sum(mask&~y))
        m={k:tbl[k][j] for k in tbl}
        def near(q,k):
            if q is None: return False
            v=m[k]
            return abs(q-float(v))<=.5*10**(-len(v.split(".")[-1]))+1e-12
        matches=Counter({"minority_positive_sens_spec":0,"ordinary_consistent_positive_sens_spec":0,
                         "minority_positive_all_five":0,"ordinary_consistent_positive_all_five":0,
                         "minority_sens_spec_majority_ppv_npv_all_five":0})
        for mode,P,N in [("minority",neg,pos),("ordinary_consistent",pos,neg)]:
            for tp in range(P+1):
                for tn in range(N+1):
                    fp,fn=N-tn,P-tp
                    if not (near(tp/P,"Sensitivity") and near(tn/N,"Specificity")): continue
                    pre=tp/(tp+fp) if tp+fp else None; npv=tn/(tn+fn) if tn+fn else None
                    matches[mode+"_positive_sens_spec"]+=1
                    if near((tp+tn)/(P+N),"Accuracy"):
                        if near(pre,"PPV") and near(npv,"NPV"): matches[mode+"_positive_all_five"]+=1
                        if mode=="minority" and near(npv,"PPV") and near(pre,"NPV"):
                            matches["minority_sens_spec_majority_ppv_npv_all_five"]+=1
        counts[str(j+1)]={"counts":matches,"printed":m}

    return {"S1_data_summary":out_range,
            "S1_S3_exact_sample_header_matches":288,"S3_profile_count":len(proteome.columns),
            "S3_exact_full_profile_duplicate_pairs":sum(n*(n-1)//2 for n in raw_hashes.values()),
            "figure_replay_AUC_DeLong95_train_model_only":rep,"day_based_endpoint_sensitivity_clinical":alt_a,
            "external_proteins_with_lower_min_than_training_of_nine":int(sum(lower_min)),
            "training_protein_values_altered_by_including_heldout_minimum":int(np.sum(min_affected[tr])),
            "training_records_affected_by_including_heldout_minimum":int(sum(np.any(min_affected[tr],axis=1))),
            "fixed_SAHZU_calibration":fixed,
            "external_covariate_context_intervention":{"pairwise_remaining_predictions":58*57,"changed_by_over_1e-6":altered,
                                  "largest_absolute_probability_change":round(float(max(deltas)),9),
                                  "classification_flips_at_member_count_calibrating_cutoff":flipped},
            "risks_sets":{"high_risk_SAHZU":int(sum(risk_membership&tr)),"high_risk_XJH":int(sum(risk_membership&va)),
                          "common_cutoff_interval_open_low_closed_high":np.round(common,8).tolist(),
                          "replayed_first_training_LR_positive_gt_5_cutoff":round(train_lr,8),
                          "first_LR_positive_gt_5_heldout_high_count":int(sum(va&(risk>=train_lr))),
                          "first_LR_positive_gt_5_train_confusion":train_cm},
            "S7_chemotherapy":{"S1_groups_at_Figure1e_counts":reconstructed_s7,"S7_printed_groups":pub_s7,
                              "S1_groups_Yates_p":{k:chi(v) for k,v in reconstructed_s7.items()},
                              "S7_printed_Yates_p":{k:chi(v) for k,v in pub_s7.items()},
                              "XJH_aggregate_minimum_chemotherapy_status_disagreement_if_same_roster":16},
            "table_S6_binary_metric_grid_by_data_column":counts}

def mean2(interval):
    return float((interval[0]+interval[1])/2)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir",type=Path)
    print(json.dumps(main(p.parse_args().source_dir),indent=2,sort_keys=True))
