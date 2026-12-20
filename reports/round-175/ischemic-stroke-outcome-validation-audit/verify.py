#!/usr/bin/env python3
"""Aggregate checks of published acute-ischemic-stroke prediction studies."""
from fractions import Fraction as F
from itertools import product
from json import dumps
from math import exp
from pathlib import Path
from sys import argv

def r(x):
    return round(float(x),12)

def ceil(x):
    return (x.numerator+x.denominator-1)//x.denominator

def parsed(x,step):
    p=F(x)
    return p-step/2,p+step/2

def number_grid(n,label,step):
    if label is None:
        return range(n+1)
    lo,hi=parsed(label,step)
    return range(max(0,ceil(n*lo)), min(n,ceil(n*hi)-1)+1)

def close(a,n,tag,step):
    if tag is None:
        return True
    if not n:
        return False
    lo,hi=parsed(tag,step)
    return lo <= F(a,n) < hi

def possible(N,labels,step,force_m=None):
    # labels = specificity, sensitivity, PPV, accuracy, NPV.
    sp,se,ppv,acc,npv=labels
    results=[]
    grid=range(1,N) if force_m is None else [force_m]
    allowed_acc=number_grid(N,acc,step)
    for m in grid:
        n=N-m
        for tp,tn in product(number_grid(m,se,step),number_grid(n,sp,step)):
            if tp+tn not in allowed_acc:
                continue
            if close(tp,tp+n-tn,ppv,step) and close(tn,tn+m-tp,npv,step):
                results.append([m,n,tp,tn])
    return results

def measures(v):
    m,n,tp,tn=v
    return {"Se":r(F(tp,m)),"Sp":r(F(tn,n)),"PPV":r(F(tp,tp+n-tn)),
        "NPV":r(F(tn,tn+m-tp)),"Accuracy":r(F(tp+tn,m+n))}

def p_from_ppv(s,t,q):
    return q*(1-t)/(s*(1-q)+q*(1-t))

def p_from_npv(s,t,v):
    return t*(1-v)/(t*(1-v)+v*(1-s))

def corners(values,step):
    return product(*(parsed(x,step) for x in values))

def rang(v):
    vals=list(v)
    return [r(min(vals)),r(max(vals))]

def prevalence_roc(sp,se,ppv,acc,step):
    a=[(t-c)/(t-s) for t,s,c in corners([sp,se,acc],step)]
    b=[p_from_ppv(s,t,q) for t,s,q in corners([sp,se,ppv],step)]
    return {"from_accuracy":rang(a),"from_PPV":rang(b),"minimum_distance":r(min(b)-max(a))}

li_rows=[["LR",".912",".620",".761",".821"],
["SVM",".912",".602",".756",".816"],
["RFC",".883",".657",".717",".813"],
["XGBoost",".895",".630",".731",".813"],
["DNN",".891",".556",".811",".821"],
["LR21",".921",".593",".780",".821"],
["RFC21",".950",".500",".818",".810"]]

def nanjing_ml():
    step=F(1,1000)
    ret={}
    for label,sp,se,ppv,acc in li_rows:
        configurations=possible(347,[sp,se,ppv,acc,None],step)
        d={"printed_Sp_Se_PPV_Acc":[sp,se,ppv,acc],"all_rate_matches":configurations}
        if label in ["DNN","LR21"]:
            a=possible(347,[sp,se,None,None,None],step,108)
            b=possible(347,[None,se,ppv,acc,None],step)
            d.update({"published_Se_Sp_at_108_239":[{"matrix":v,"metrics":measures(v)} for v in a],
                "published_Se_PPV_Acc_without_setting_m":[{"matrix":v,"metrics":measures(v)} for v in b],
                "continuous_prevalence_ranges_with_printed_rounding":prevalence_roc(sp,se,ppv,acc,step)})
        ret[label]=d
    assert sorted(k for k,x in ret.items() if not x["all_rate_matches"])==["DNN","LR21"]
    assert all(x["all_rate_matches"][0][:2]==[108,239] for x in ret.values() if x["all_rate_matches"])
    assert len(ret["DNN"]["published_Se_PPV_Acc_without_setting_m"])==1
    assert len(ret["LR21"]["published_Se_PPV_Acc_without_setting_m"])==1
    assert all(ret[m]["continuous_prevalence_ranges_with_printed_rounding"]["minimum_distance"]>0 for m in ["DNN","LR21"])
    records=[1213,200,108,123]
    return {"total_n":1735,"unfavorable_total":541,"training_n":1388,
        "training_mRS_favorable_unfavorable":[955,433],"holdout_n":347,
        "derived_holdout_margins":[541-433,(1735-541)-955],
        "configuration_order":["reference_positive","reference_negative","TP","TN"],
        "table3":ret,"methods_cohort":3231,"results_registry":3379,"results_exclusion_categories":records,
        "results_remaining_by_arithmetic":3379-sum(records),"source_pool_if_using_methods_margins":3231-sum(records)}

def chi8(x):
    t=x/2
    return exp(-t)*(1+t+t**2/2+t**3/6)

def shantou():
    step=F(1,100)
    shown=[".69",".84",".89",".80",".58"]
    configs=possible(407,shown,step)
    positives=sorted(set(z[0] for z in configs))
    p=[p_from_npv(s,t,v) for s,t,v in corners([shown[1],shown[0],shown[4]],step)]
    maximum=F(301,407)
    assert min(p)>maximum
    assert len(configs)==6 and positives==[305,306,307,308]
    assert not list(number_grid(407,".2220",F(1,10000)))
    assert list(number_grid(1356,".2220",F(1,10000)))==[301]
    return {"study_total_n":1356,"study_unfavorable_n":301,"training_n":949,"validation_n":407,
        "validation_printed_Sp_Se_PPV_Acc_NPV":shown,"all_rate_matches":[{"matrix":v,"metrics":measures(v)} for v in configs],
        "possible_positive_counts_for_full_validation":positives,"range_of_positive_fraction_from_Se_Sp_NPV_only":rang(p),
        "max_unfavorable_fraction_if_all_301_in_validation":r(maximum),
        "possible_observed_counts_that_print_22_20_percent_n407":list(number_grid(407,".2220",F(1,10000))),
        "possible_observed_counts_that_print_22_20_percent_n1356":list(number_grid(1356,".2220",F(1,10000))),
        "printed_predicted_mean_training_validation":[.2223,.2172],
        "recomputed_observed_fraction_total":r(F(301,1356)),
        "nearby_validation_observed_fractions":[[a,r(F(a,407))] for a in [90,91]],
        "calibration_chi_square_df8_P_train_and_validation":[r(chi8(11.12)),r(chi8(6.69))]}

def nade():
    stages=[("<.10",116,9,True),("<.40",386,66,True),(">.80",25,21,False)]
    rows=[]
    for t,a,p,low in stages:
        tp,tn=((140-p,a-p) if low else (p,359-(a-p)))
        d={"printed_risk_segment":t,"size_of_segment":a,"segment_with_unfavorable_mRS":p}
        d["recomputed_from_segment"]=measures([140,359,tp,tn])
        rows.append(d)
    return {"source_n":499,"unfavorable_n":140,"favorable_n":359,"rows":rows,
         "original_auc":.791,"NADE_auc_in_later_comparator":.813,
         "RFC_auc_in_later_comparator":.862,"RFC_to_NADE_comparison_P":.011,
         "original_window":["2013-05","2018-05"],"later_comparison_window":["2016-09","2019-03"],
         "window_intersection":["2016-09","2018-05"]}

def dfs():
    # Synthetic demonstration: correlation is unchanged by positive linear rescaling.
    obs=[F(1,10),F(2,10),F(3,10)]
    pred=[2*s for s in obs]
    assert all(t==2*s for s,t in zip(obs,pred))
    diff=sum(pred)/3-sum(obs)/3
    return {"DFS_AIS_CNSR_n_train_validate":[12026,7215,4811],"original_registry_window":["2007-09","2008-08"],
        "external_claim_limit":"论文方法明示同登记随机留出。",
        "validation_Hosmer_Lemeshow_P_all_four":"<.001",
        "synthetic_observed":[r(q) for q in obs],"synthetic_predicted":[r(q) for q in pred],
        "synthetic_r":1,"synthetic_predicted_minus_observed_average":r(diff)}

def main():
    return {"Li2020":nanjing_ml(),"Xiao2026":shantou(),"Sun2019":nade(),"Ji2014":dfs(),
        "domestic2022_journal_abstract":{"sample_size":8230,"one_year_unfavorable":2360,
        "CNSR_label":True,"first_stroke":True,
        "named_variable_timing":"出院NIHSS及1年服药依从",
        "outcome_timing":"1年mRS","AUCs_in_printed_order":[.857,.856,.856,.853,.846]}}

if __name__=="__main__":
    serial=dumps(main(),ensure_ascii=False,indent=2,sort_keys=True)+"\n"
    if "--check" in argv:
        if Path(__file__).with_name("results.json").read_bytes()!=serial.encode():
            raise SystemExit("results.json differs")
    else:
        print(serial,end="")
