#!/usr/bin/env python3
"""Audit assay detection and endpoint coding using only aggregate public results."""
import argparse,hashlib,io,json
from pathlib import Path
from urllib.request import urlopen
from itertools import product
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata,norm

ROOT = Path(__file__).resolve().parent
FILES = json.loads((ROOT/"sensitivity-sources.json").read_text())["files"]
GENES = ("PDP1","ALR","ENOG","FYCO1","STXB1","ARH40","RIMC1","NPC2","MTMR5")
UNIPROT = ("Q9P0J1","P55789","P09104","Q9BQS8","P61764","Q8TER5","A6NDU8","P61916","O95248")

def load(name,local):
    v=FILES[name]
    if local:
        b=(local/v["filename"]).read_bytes()
    else:
        with urlopen(v["url"],timeout=120) as r: b=r.read()
    assert hashlib.sha256(b).hexdigest()==v["sha256"],name
    return pd.read_csv(io.BytesIO(b))

def fit(x,y,train):
    x=np.asarray(x,dtype=float)
    mu=x[train].mean(0); sd=x[train].std(0)
    xx=np.column_stack([np.ones(len(x)),(x-mu)/np.where(sd>0,sd,1)])
    d=xx[train]; f=y[train]
    def obj(z):
        u=d@z
        return float(np.sum(np.logaddexp(0,u)-f*u)), d.T@(expit(u)-f)
    def hess(z):
        h=expit(d@z)
        return d.T@((h*(1-h))[:,None]*d)
    r=minimize(obj,np.zeros(d.shape[1]),method="trust-exact",jac=True,hess=hess,
               options={"gtol":1e-10})
    assert np.max(np.abs(obj(r.x)[1]))<1e-5
    return xx@r.x

def interval(y,s):
    comp=s[y][:,None]-s[~y][None,:]
    v=(comp>1e-12)+.5*(np.abs(comp)<=1e-12)
    z=v.mean(); v1,v2=v.shape
    a=norm.ppf(.975)*np.sqrt(v.mean(1).var(ddof=1)/v1+v.mean(0).var(ddof=1)/v2)
    return [round(float(k),9) for k in (z,z-a,z+a)]

def main(local):
    C=load("follow_up",local).set_index("PatientID")
    P=load("proteome",local).set_index("Unnamed: 0")[C.index]
    tr=C.Hospital.eq("SAHZU").to_numpy(); va=C.Hospital.eq("XJH").to_numpy()
    y=C.Survival_over_5years.eq("Yes").to_numpy()
    t=C["Survival_time(Day)"].to_numpy()
    names=[f"1/sp/{u}/{n}_HUMAN" for u,n in zip(UNIPROT,GENES)]
    M=P.loc[names].notna().to_numpy().T
    observed=P.notna().sum(axis=0).to_numpy()
    Clin=np.column_stack([*(C.Location.eq(k) for k in ("Left","Right","Sigmoideum","Transverse")),
                          *(C.Pathological_type.eq(k) for k in ("Mixed","Mucious adenocarcinoma")),
                          C.MSI_statu.eq("MSS"),C.All_Stage.str.startswith("III")])
    inputs=dict(
        total_proteins_detected=observed[:,None],number_detected_of_nine=M.sum(1)[:,None],
        nine_binary_detection_indicators=M,clinical_only=Clin,
        clinical_plus_nine_binary_detection_indicators=np.column_stack([Clin,M]))
    result={}
    for k,fx in inputs.items():
        s=fit(fx,y,tr)
        result[k]={h:interval(y[m],s[m]) for h,m in (("SAHZU",tr),("XJH",va))}
    clinical=fit(Clin,y,tr)
    # Group indistinguishable rows by the exact discrete clinical design, preserving
    # the correct averaged rank if floating-point implementations perturb ties.
    ranks=rankdata(np.round(clinical[tr],11))
    known_y=(y&(t>=1825))[tr]
    amb=(y&(t<1825))[tr]
    b0=float(sum(ranks[known_y])); p0=int(sum(known_y))
    n=len(ranks)
    assert len(ranks[amb])==12
    aucs=[]
    for coding in product((0,1),repeat=12):
        v=np.array(coding,dtype=bool)
        p=p0+int(sum(v))
        aucs.append((b0+sum(ranks[amb][v]) - p*(p+1)/2)/(p*(n-p)))
    summary={}
    by_detect={}
    for h,m in (("SAHZU",tr),("XJH",va)):
        summary[h]={"N":int(sum(m)),"missing_any_of_nine":int(sum(m&~M.all(1))),
                    "all_nine_detected":int(sum(m&M.all(1))),
                    "all_nine_detected_y_yes":int(sum(m&M.all(1)&y)),
                    "all_nine_detected_y_no":int(sum(m&M.all(1)&~y)),
                    "at_least_eight_detected":int(sum(m&(M.sum(1)>=8)))}
        by_detect[h]={n:{"Yes":int(sum(m&y&M[:,j])),"No":int(sum(m&~y&M[:,j]))} for j,n in enumerate(GENES)}
    lookup={}
    for h,m in (("SAHZU",tr),("XJH",va)):
        lookup[h]={"paper_labels":int(sum(y&m)),
                   "known_yes_if_day_column_is_observation_length":int(sum(y&m&(t>=1825))),
                   "early_time_y_yes":int(sum(y&m&(t<1825)))}
    return {"detections":summary,"detection_count_by_published_label":by_detect,
            "blind_to_measured_abundance_AUC_DeLong95":result,
            "cohort_endpoint_counts":lookup,
            "fixed_clinical_ranking_endpoint_sensitivity":{"assignments":len(aucs),
                 "all_early_yes_reclassified_negative_auc":round(float(aucs[0]),9),
                 "all_early_yes_retain_published_labels_auc":round(float(aucs[-1]),9),
                 "min_auc_over_assignments":round(float(min(aucs)),9),
                 "max_auc_over_assignments":round(float(max(aucs)),9),
                 "exclude_12_early_yes_from_test_only":interval(y[tr][~amb],clinical[tr][~amb])[0]}}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--source-dir",type=Path)
    print(json.dumps(main(p.parse_args().source_dir),indent=2,sort_keys=True))
