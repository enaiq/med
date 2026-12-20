#!/usr/bin/env python3
"""Audit published group totals, exact paired bounds, and illustrative transport."""
import json
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path

D=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def compatible(nums, n, obs, places, scale):
    target=F(str(obs))
    err=F(1,2*10**places)
    return [k for k in nums if abs(F(k*scale,n)-target)<=err]

def exact_paired(n, x, y):
    """Two-sided exact conditional McNemar for each joint table from margins."""
    out=[]
    for common in range(max(0,x+y-n), min(x,y)+1):
        b,c=x-common,y-common
        d=b+c
        numerator=sum(comb(d,i) for i in range(min(b,c)+1))
        p=min(F(1), F(2*numerator,2**d))
        out.append((common,p))
    return {"feasible_joint_counts":len(out),
            "shared_margin_count_range":[out[0][0],out[-1][0]],
            "minimum_p":float(min(p for _,p in out)),
            "maximum_p":float(max(p for _,p in out))}

def stat(cap, reference, n1,n0):
    return {"sensitivity":exact_paired(n1,cap["TP"],reference["TP"]),
            "specificity":exact_paired(n0,cap["TN"],reference["TN"]),
            "accuracy":exact_paired(n1+n0,cap["TP"]+cap["TN"],reference["TP"]+reference["TN"])}

def li():
    a=D["lia2023"]
    n1,n0=a["positives"],a["negatives"]
    m={}
    for key,co,auc,se,sp,j in a["roc"]:
        [tp]=compatible(range(n1+1),n1,se,2,100)
        [tn]=compatible(range(n0+1),n0,sp,2,100)
        jcalc=tp/n1+tn/n0-1
        m[key]={"TP":tp,"FN":n1-tp,"FP":n0-tn,"TN":tn,"auc_printed":auc,
                "youden_recalculated":jcalc, "youden_printed":j,
                "rounded_youden_agrees":abs(jcalc-j)<=.005,
                "accuracy_pct":100*(tp+tn)/(n1+n0)}
    base=0
    wins=F(0)
    for p,q in zip(a["stage_recurrence"],a["stage_nonrecurrence"]):
        wins+=p*(base+F(q,2))
        base+=q
    return {"confusion":m,"model_minmax_exact_pairwise_P":{k:stat(m["model"],z,n1,n0) for k,z in m.items() if k!="model"},
            "ordinal_stage_auc_from_published_table1_pair_counts":float(wins/(n1*n0)),
            "case_group_count":n1,"literal_treated_case_group_excess":a["body_treated_each_group"]-n1,
            "radiotherapy_case_pct":a["radiotherapy_recurrence"]*100/n1}

def earlier():
    a=D["liang2021"]
    def shared_dens(j):
        return [n for n in range(1,87) if all(compatible(range(n+1),n,row[j],2,100)
                                            for row in a["summary_rates"])]
    pp,nn=shared_dens(1),shared_dens(2)
    pairs=[(p,n) for p,n in product(pp,nn) if p+n==a["neuroblastoma_n"]]
    return {"candidate_common_positive_N_up_to_86":pp,"candidate_common_negative_N_up_to_86":nn,
            "pairs_if_one_complete_86_person_cohort":pairs,
            "compatibility_if_full_86_cases_50_controls":all(
                compatible(range(87),86,z[1],2,100) and compatible(range(51),50,z[2],2,100)
                for z in a["summary_rates"])}

def chrom():
    a=D["chang_chrom"]
    n1,n0=a["positive"],a["negative"]
    m={}
    for key,co,se,sp,auc,lr1,lr0,fp1,fp0 in a["rows"]:
        [tp]=compatible(range(n1+1),n1,se,3,1)
        [tn]=compatible(range(n0+1),n0,sp,3,1)
        fn=n1-tp
        fp=n0-tn
        lrplus=(tp/n1)/(fp/n0) if fp else None
        lrminus=(fn/n1)/(tn/n0)
        m[key]={"TP":tp,"FN":fn,"FP":fp,"TN":tn,"auc_printed":auc,
                "sensitivity_pct":100*tp/n1,"specificity_pct":100*tn/n0,"FNR_pct":100*fn/n1,
                "FPR_pct":100*fp/n0,"LRplus":lrplus,"LRminus":lrminus,
                "FNR_prose_pct":fp1,"FPR_prose_pct":fp0,
                "prose_FNR_allowed_counts":compatible(range(n1+1),n1,fp1,2,100),
                "prose_FPR_allowed_counts":compatible(range(n0+1),n0,fp0,2,100)}
    assert m["HPLC_HVA"]["FN"]==a["dual_negative"]+a["hva_only_negative"]
    assert m["HPLC_VMA"]["FN"]==a["dual_negative"]+a["vma_only_negative"]
    j=m["HPLC_joint"]
    r={}
    for per100k in a["prevalence_scenarios_per100k"]:
        projected_tp=per100k*j["TP"]/n1
        projected_fp=(100000-per100k)*j["FP"]/n0
        r[str(per100k)]={"true_positive_per100k":projected_tp,"false_positive_per100k":projected_fp,
                        "PPV_pct":100*projected_tp/(projected_tp+projected_fp)}
    return {"confusion":m,"joint_minmax_exact_pairwise_P":{k:stat(j,z,n1,n0) for k,z in m.items() if k!="HPLC_joint"},
            "joint_PPV_study_pct":100*j["TP"]/(j["TP"]+j["FP"]),
            "hypothetical_population_transport_holding_se_sp_fixed":r}

def historical():
    a=D["germany"]
    p,fp,f1,f2=a["screen_detected"],a["false_positive"],a["false_negative_2002"],a["false_negative_final"]
    neg=a["screened"]-p-f1
    q=D["quebec"]
    return {"germany_2002_observed_raw":{"sensitivity_pct":100*p/(p+f1),"specificity_pct":100*(neg-fp)/neg,
                  "PPV_pct":100*p/(p+fp),"false_positive_per100k_screened":100000*fp/a["screened"]},
            "germany_final_observed_case_fraction_detected_pct":100*p/(p+f2),
            "germany_false_negative_count_change":f2-f1,
            "quebec_raw_deaths_per100k_invited":100000*q["NB_deaths"]/q["invited"],
            "quebec_first_visit_pct":100*q["stage1_count"]/q["invited"],
            "quebec_second_visit_pct":100*q["stage2_count"]/q["invited"]}

def rr(x):
    if isinstance(x,float):
        return float(f'{x:.12g}') if abs(x)<1e-8 else round(x,9)
    if isinstance(x,list):
        return [rr(v) for v in x]
    if isinstance(x,dict):
        return {k:rr(v) for k,v in x.items()}
    return x

print(json.dumps(rr({"lia_2023":li(),"li_2021_abstract_denominator_check":earlier(),"chang_chrom":chrom(),
                     "historical_population_studies":historical()}),ensure_ascii=False,indent=2,sort_keys=True))
