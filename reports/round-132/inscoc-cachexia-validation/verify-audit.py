#!/usr/bin/env python3
"""Offline published-aggregate audit; no person data or network."""
import json
from pathlib import Path
from fractions import Fraction as Q

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf8"))
def f(x): return float(x)
def near(x,y,digits):
    return y is None or abs(x-Q(str(y)))<Q(1,2*10**digits)

s=D["Song"]; a=s["total_no"]; b=s["total_yes"]; n=a+b
nz=[i+j for i,j in zip(s["no"],s["yes"])]
d=s["all"]-n; sl=s["grades"][-1]-nz[-1]
so={"N_treatment_table":n,"total_minus_grade_rows":n-sum(nz),"no_margin_minus_grade_rows":a-sum(s["no"]),
    "yes_margin_minus_grade_rows":b-sum(s["yes"]),"grade_N":nz,"baseline_minus_grade_N":[g-h for g,h in zip(s["grades"],nz)],
    "enteral_margin_minus_grade_rows":s["total_enteral"]-sum(s["enteral"]),
    "parenteral_margin_minus_grade_rows":s["total_parenteral"]-sum(s["parenteral"]),
    "both_margin_minus_grade_rows":s["total_both"]-sum(s["both"]),
    "no_fraction_observed":a/n,"severe_no_fraction_observed":s["no"][-1]/nz[-1],
    "all_no_bounds_subgroup_assumption":[a/s["all"],(a+d)/s["all"]],
    "severe_no_bounds_subgroup_assumption":[s["no"][-1]/s["grades"][-1],(s["no"][-1]+sl)/s["grades"][-1]],
    "normal_parenteral_pct":100*s["parenteral"][0]/nz[0]}
h=D["Huo"]; N=h["n"]; P=h["reference_positive"]; O=N-P
ans={}
for name,Y,se,sp,lp,lm,auc,yj in h["rows"]:
    options=[]; match=[]
    for tp in range(min(Y,P)+1):
        fp=Y-tp; tn=O-fp; fn=P-tp
        if tn<0: continue
        e=Q(tp,P); v=Q(tn,O)
        if not (near(100*e,se,1) and near(100*v,sp,1)): continue
        row=[tp,fp,tn,fn]; options.append(row)
        if fp and near(e/Q(fp,O),lp,3) and near((1-e)/v,lm,3) and near((e+v)/2,auc,3) and near(e+v-1,yj,3):
            match.append(row)
    ans[name]={"compatible_at_published_n":options,"joint_LR_AUC_Youden":match}
R=h["rows"][-1][1]
pe=Q(R*P+(N-R)*O,N*N)
subset={"FP":0,"FN":P-R,"sensitivity":f(Q(R,P)),"binary_AUC":f((Q(R,P)+1)/2),
        "kappa":f((Q(R+O,N)-pe)/(1-pe)), "retained_above5":h["only_weight_gt5"]}
u=D["Huang"];z={}
for m in ("RSF_12m","GBM_12m"):
    z[m]=[[k,p,l,h,not(l<=p<=h)] for k,p,l,h in u[m]]
out={"Song":so,"Huo":{"published_row_compatibility":ans,"omitted_RMM_nested_case":subset},
     "Huang":{"point_vs_intervals":z,"fujian_high_AUC_difference":f(Q(".744")-Q(".693")),
              "fujian_high_Brier_difference":f(Q(".204")-Q(".222")),
              "figure4_A_total_event_fraction":u["all_followup_deaths_figure4A"]/u["followup_n"],
              "cachexia_event_fraction":u["deaths_cachexia"]/u["followup_cachexia_n"]}}
assert [len(ans[k]["joint_LR_AUC_Youden"]) for k in ("MAMA","FFMI","CC")]==[1,1,1]
assert all(not ans[k]["compatible_at_published_n"] for k in ("HGS","NLR","without RMM"))
assert (n,sum(nz),d,sl)==(46456,46391,1032,130)
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
