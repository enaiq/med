#!/usr/bin/env python3
"""Read the published aggregates and reproduce conservative rounding tests."""
import json
import math
from decimal import Decimal
from pathlib import Path

d=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
pan=d["cmace2022"]
N=pan["reported_n"]["NC"]
M=pan["reported_n"]["MCI"]


def near_rate(x,n,mult=100,w=.005):
    v=Decimal(str(x))
    h=Decimal(str(w))
    left=max(0,math.ceil((v-h)*n/mult))
    right=min(n,math.floor((v+h)*n/mult))
    return list(range(left,right+1))


def rate_candidates(x,max_n):
    return [(k,n) for n in range(1,max_n+1) for k in near_rate(x,n)]


def pearson_2x2(observed):
    rs=[sum(row) for row in observed]
    cs=[sum(x) for x in zip(*observed)]
    T=sum(rs)
    E=[[r*c/T for c in cs] for r in rs]
    v=math.fsum((x-e)**2/e for row,t in zip(observed,E) for x,e in zip(row,t))
    return v,math.erfc(math.sqrt(v/2))


def acceptable(lo,hi,x):
    return lo<=x+.00050000001 and hi>=x-.00050000001


def t_row(a,s,b,t,z):
    dif=abs(a-b);p=abs(z)
    shi,slo=(s+.005)**2,(s-.005)**2
    thi,tlo=(t+.005)**2,(t-.005)**2
    ww,ss=set(),set()
    for n in range(2,N+1):
        for m in range(2,M+1):
            low=(dif-.01)/math.sqrt(shi/n+thi/m)
            high=(dif+.01)/math.sqrt(slo/n+tlo/m)
            step=(1/n+1/m)/(n+m-2)
            pl=(dif-.01)/math.sqrt(((n-1)*shi+(m-1)*thi)*step)
            ph=(dif+.01)/math.sqrt(((n-1)*slo+(m-1)*tlo)*step)
            if acceptable(low,high,p): ww.add((n,m))
            if acceptable(pl,ph,p): ss.add((n,m))
    ga=(max(0.,dif-.01)/math.sqrt(shi/N+thi/M),(dif+.01)/math.sqrt(slo/N+tlo/M))
    po=(1/N+1/M)/(N+M-2)
    gb=(max(0.,dif-.01)/math.sqrt(((N-1)*shi+(M-1)*thi)*po),
        (dif+.01)/math.sqrt(((N-1)*slo+(M-1)*tlo)*po))
    shape=lambda x:{"count":len(x),"max_n_total":max((a+b for a,b in x),default=None)}
    tx={"printed_t":z,"whole_sample_welch":(a-b)/math.sqrt(s*s/N+t*t/M),
        "whole_sample_equal_var_t":(a-b)/math.sqrt(((N-1)*s*s+(M-1)*t*t)*po),
        "whole_sample_abs_welch_rounding_band":ga,"whole_sample_abs_equal_var_rounding_band":gb,
        "whole_sample_t_compatible":(N,M) in (ww|ss),
        "welch_reduced_sample":shape(ww),"equal_var_reduced_sample":shape(ss)}
    return tx,ww,ss


def t_and_ROC():
    tests={}
    welch={}
    student={}
    for name,a,s,b,t,z in pan["table1_continuous"]:
        c,w,p=t_row(a,s,b,t,z)
        tests[name]=c
        welch[name]=w
        student[name]=p
    keys=["avlt-immediate","avlt-delayed","avlt-recog","bnt","aft","stt-a","stt-b"]
    commons0=set.intersection(*(welch[k] for k in keys))
    commons1=set.intersection(*(student[k] for k in keys))
    commons2=set.intersection(*(welch[k]|student[k] for k in keys))
    rs={}
    for name,auc,lo,hi,cut,se,sp in pan["table2"]:
        pos=rate_candidates(se,M)
        neg=rate_candidates(sp,N)
        mp={m for k,m in pos};nn={n for k,n in neg}
        rs[name]={"auc_and_CI_printed":[auc,lo,hi],"cutoff":cut,
                  "reported_sensitivity_and_specificity_percent":[se,sp],
                  "full_n_MCI_candidate_numerators":near_rate(se,M),
                  "full_n_NC_candidate_numerators":near_rate(sp,N),
                  "MCI_fractions_at_or_below_full_group":pos,
                  "minimum_MCI_reduction_for_raw_point":M-max(mp),
                  "joint_Se_Sp_t_NC_MCI_denominators_for_Welch":sorted((a,b) for a,b in welch[name] if a in nn and b in mp),
                  "joint_Se_Sp_t_NC_MCI_denominators_for_equal_var":sorted((a,b) for a,b in student[name] if a in nn and b in mp)}
    return {"continuous_rows":tests,"complete_n_row_matches":sum(b["whole_sample_t_compatible"] for b in tests.values()),
            "standard_neuropsych_common_reduced_n_matches":{"all_Welch":len(commons0),"all_equal_var":len(commons1),
                                                          "test_can_vary_by_row":len(commons2)},
            "ROC_and_test_joint_checks":rs}


def subgroup_and_education():
    c=pan["table3_auc"]["cmace"]
    sc=d["national_formal"]["cn2025"]
    e=sc["boundary_example"]
    p=e["ACE_score"]
    a=sc["ACE_thresholds"][1]
    b=sc["ACE_table2_thresholds"][0]
    orig=d["pan_full_2022"]
    return {"Table3_group_count_sums":{k:sum(v) for k,v in pan["table3_n"].items()},
            "Table1_count_sums":pan["reported_n"],
            "cmace_old_higher_education_minus_old_lower_education_AUC":c[3]-c[2],
            "age_education_cells_point_centers":c,
            "education_boundary_example_as_printed":{
                "common_input_education_years":e["education_years"],"ACE_score":p,
                "body_middle_label_threshold":a,"table2_junior_middle_threshold":b,
                "Pan_literal_1_to_9_years_threshold":orig["cuts"][0],
                "body_at_or_below":p<=a,"table2_at_or_below":p<=b,
                "Pan_at_or_below_under_same_numeric_rule":p<=orig["cuts"][0]},
            "official_Pan_education_years_literally_as_printed":orig["education_years_literal"]}


x=pan["table1_sex"]
v,p=pearson_2x2([x["NC"],x["MCI"]])
assert sum(x["NC"])==N and sum(x["MCI"])==M
h=d["hsieh_original_mace"]
li=d["li2019_context"]
print(json.dumps({"Pan_Table1_sex":{"recalculated_chi2":v,"two_sided_p":p,"printed":x["chi2_printed"],
                                   "printed_p_lt":x["p_printed_lt"],
                                   "p_min_bound_from_rounded_chi2":
                                       math.erfc(math.sqrt((x["chi2_printed"]+.0005)/2))},
                  "Pan_and_consensus_subgroups":subgroup_and_education(),
                  "Pan_continuous_and_ROC":t_and_ROC(),
                  "scale_comparators":{"Hsieh_independent_validation_n":sum(h["independent_validation"].values()),
                                       "original_MACE_vs_C_MACE_max":[h["maximum_score"],pan["length_short_total"]],
                                       "Li_ACE_version_MCI_full_group_empirical_positive_control":{
                                           "positive_numerator":near_rate(li["ACE_mci_SE"],li["ACE_sample_counts"][1],mult=1),
                                           "negative_numerator":near_rate(li["ACE_mci_SP"],li["ACE_sample_counts"][0],mult=1)}}},
                 sort_keys=True,indent=2,ensure_ascii=False))
