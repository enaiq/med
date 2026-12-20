"""Reproduce public aggregate arithmetic only; Python 3 standard library."""
import json
import math
from fractions import Fraction

def f(x):
    return float(x)

def pct(a,b):
    return f(100*Fraction(a,b))

def p1(x):
    return math.erfc(math.sqrt(x/2))

def overlap(l1,u1,l2,u2):
    return max(l1,l2)<min(u1,u2)

def interval_p(e,lo,hi):
    d=math.log(hi/lo)/3.92
    return math.erfc(abs(math.log(e)/d)/math.sqrt(2))

h=.0005
rows=[
    ("ca125_ge35",.886,.234,28.983,1.360,.630,1.860,".079",True,25),
    ("figo",.576,.092,27.004,2.210,1.510,3.230,"<.01",False,None),
    ("diameter_ge5",.334,.067,13.672,1.890,1.080,3.010,".041",True,38),
    ("vascular_embolus",.545,.097,20.669,2.410,1.530,3.480,".001",True,21),
    ("node_positive",.973,.347,32.665,1.740,.880,2.130,".098",True,4),
]
D=46
checked={}
for key,b,se,w,hr,lo,hi,p,is_binary,group_size in rows:
    exp_min,exp_max=math.exp(b-h),math.exp(b+h)
    w_min,w_max=((b-h)/(se+h))**2,((b+h)/(se-h))**2
    ci_se_max=math.log((hi+h)/(lo-h))/3.92
    p_wald_min,p_wald_max=p1(w+h),p1(w-h)
    p_lo,p_hi=(0.,float(p[1:])) if p.startswith("<") else (float(p)-h,float(p)+h)
    status={
       "printed":[b,se,w,hr,lo,hi,p],
       "exp_B":math.exp(b),
       "exp_B_rounding_range":[exp_min,exp_max],
       "exp_B_can_round_to_print":overlap(exp_min,exp_max,hr-h,hr+h),
       "Wald_from_B_and_SE":(b/se)**2,
       "Wald_from_B_SE_rounding_range":[w_min,w_max],
       "Wald_can_round_to_print":overlap(w_min,w_max,w-h,w+h),
       "P_from_printed_Wald_df1":p1(w),
       "P_from_printed_Wald_rounding_range":[p_wald_min,p_wald_max],
       "printed_Wald_P_df1_compatible":overlap(p_wald_min,p_wald_max,p_lo,p_hi),
       "CI_from_B_and_SE_linear_log_Wald":[math.exp(b-1.96*se),math.exp(b+1.96*se)],
       "CI_log_Wald_center":math.sqrt(lo*hi),
       "CI_log_Wald_SE_max_from_print":ci_se_max,
    }
    if is_binary:
        info_max=D/4
        if group_size < D/2:
            info_max=min(info_max,group_size*(1-group_size/D))
        status.update({"conditional_binary_se_min":1/math.sqrt(info_max),
                       "SE_max_printed":se+h,
                       "conditional_printed_SE_above_bound":se+h>=1/math.sqrt(info_max),
                       "conditional_Wald_CI_SE_above_bound":ci_se_max>=1/math.sqrt(info_max)})
    checked[key]=status
assert sum(i["exp_B_can_round_to_print"] for i in checked.values())==0
assert sum(i["Wald_can_round_to_print"] for i in checked.values())==0
assert [i for i in checked if checked[i]["printed_Wald_P_df1_compatible"]]==["figo"]
assert all(not i["conditional_printed_SE_above_bound"] for i in checked.values() if "conditional_printed_SE_above_bound" in i)
assert all(not i["conditional_Wald_CI_SE_above_bound"] for i in checked.values() if "conditional_Wald_CI_SE_above_bound" in i)
ch_age={"n":83,"median_rank":42,"count_strictly_below_45":43,"count_at_least_45":40,"published_median":50,"integer_age_median_upper":44}
assert ch_age["median_rank"]<=ch_age["count_strictly_below_45"]
ch_sub=[
    ("LMS",33,13,20),("ESS",25,8,16),("AS",20,15,4),("UUS",5,1,3)
]
ch_stage={"stageI_n":62,"stageI_table_5y_n":35,"stageI_table_print_pct":56.5,
          "stageI_discussion_print_pct":83.9,"stageI_table_count_pct":pct(35,62),
          "display_difference_percentage_points":27.4,
          "stageI_if_83_9_is_raw_on_62":[i for i in range(63) if abs(pct(i,62)-83.9)<.05]}
cohort={"full":155,"diagnostic_classification_results":115,"abstract_word_count":15,
        "counts":[63,29,23],
        "percentages_printed":[54.78,25.22,14.84],
        "with_subset_denominator":[pct(i,115) for i in (63,29,23)],
        "with_full_denominator":[pct(i,155) for i in (63,29,23)],
        "stageI_count":130,"stageI_preoperative_print_pct":83.87,"stageI_later_print_pct":83.37,
        "stageI_count_pct":pct(130,155)}
assert sum(cohort["counts"])==cohort["diagnostic_classification_results"]
assert [round(x,2) for x in cohort["with_subset_denominator"]]==[54.78,25.22,20]
assert round(cohort["with_full_denominator"][2],2)==14.84
controls=[]
for label,hr,lo,hi,p in [("adjusted_OS_mitotic_index",3.283,1.426,7.559,.005),
                          ("adjusted_DFS_size",4.071,1.205,13.752,.024),
                          ("adjusted_DFS_mitotic_index",3.041,1.127,8.204,.028)]:
    controls.append({"term":label,"HR":hr,"CI":[lo,hi],"P":p,
                     "CI_geometric_center":math.sqrt(lo*hi),
                     "Wald_P_from_HR_and_interval_width":interval_p(hr,lo,hi)})
assert sum(x[1] for x in ch_sub)==83 and sum(x[2] for x in ch_sub)==37 and sum(x[3] for x in ch_sub)==43
print(json.dumps({
    "cheng_table_3":checked,
    "cheng_ordinary_binary_Cox_general_SE_lower_bound":2/math.sqrt(D),
    "cheng_age":ch_age,
    "cheng_stage_I":ch_stage,
    "cheng_pathology_aggregate":[{"type":a,"n":n,"table_5y_n":b,"table_5y_pct":pct(b,n),"recurrences":c,"recurrence_pct":pct(c,n)} for a,n,b,c in ch_sub],
    "cheng_full_controls":{"table_5y_count":37,"table_5y_pct":pct(37,83),"recurrences":43,"recurrence_pct":pct(43,83)},
    "wang_classification":cohort,
    "greek_reference_controls":controls,
},ensure_ascii=False,indent=2))
