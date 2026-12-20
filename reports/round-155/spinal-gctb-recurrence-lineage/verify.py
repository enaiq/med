#!/usr/bin/env python3
"""Offline audit of publicly printed aggregate numbers only."""
from fractions import Fraction as F
from math import comb, erfc, exp, log, sqrt
import json


Z = 1.959963984540054
H = .0005


def fit(x, shown, d=3):
    h = .5*10**(-d)
    return shown-h <= x < shown+h


def x2p(v):
    return erfc(sqrt(v/2))


def study_wald(B,S,OR,L,U,X,P):
    lo_upper,hi_upper=exp(B-H+Z*(S-H)),exp(B+H+Z*(S+H))
    or_lower_bound=exp(B-H)
    or_upper_bound=exp(B+H)
    wald_lo=(B-H)**2/(S+H)**2
    wald_hi=(B+H)**2/(S-H)**2
    p_hi=x2p(wald_lo)
    p_lo=x2p(wald_hi)
    l_lo,l_hi=exp(B-H-Z*(S+H)),exp(B+H-Z*(S-H))
    or_interval_up=[(OR-H)**2/(L+H),(OR+H)**2/(L-H)]
    return {
        "printed":{"B":B,"SE":S,"OR":OR,"CI":[L,U],"Wald_chi2":X,"P":P},
        "OR_at_printed_coefficient":exp(B),
        "OR_envelope": [or_lower_bound,or_upper_bound],
        "printed_OR_overlaps_B_envelope":OR+H>=or_lower_bound and OR-H<=or_upper_bound,
        "log_Wald_interval_at_printed_centers":[exp(B-Z*S),exp(B+Z*S)],
        "wald_lower_endpoint_envelope":[l_lo,l_hi],
        "wald_upper_endpoint_envelope":[lo_upper,hi_upper],
        "wald_upper_endpoint_if_using_printed_OR_and_lower_endpoint":or_interval_up,
        "printed_lower_endpoint_overlaps_wald_envelope":L+H>=l_lo and L-H<=l_hi,
        "printed_upper_endpoint_overlaps_wald_envelope":U+H>=lo_upper and U-H<=hi_upper,
        "wald_chi2_at_printed_B_SE":(B/S)**2,
        "wald_chi2_envelope":[wald_lo,wald_hi],
        "Wald_P_from_printed_statistic":x2p(X),
        "P_envelope_from_B_SE":[p_lo,p_hi],
        "max_log_wald_SE_from_CI_width_given_endpoint_rounding":log((U+H)/(L-H))/(2*Z),
        "max_log_OR_distance_right":log((U+H)/(OR-H))
    }


def table_metrics(a,b,c,d):
    n=a+b+c+d
    den=(a+b)*(c+d)*(a+c)*(b+d)
    det=abs(a*d-b*c)
    pp=F(n*det*det,den)
    yy=F(n,den)*max(F(0),F(det)-F(n,2))**2
    def h(k):
        if not (0<=k<=a+c and 0<=a+b-k<=b+d):
            return F(0)
        return F(comb(a+c,k)*comb(b+d,a+b-k),comb(n,a+b))
    obs=h(a)
    fisher=sum(h(j) for j in range(a+b+1) if h(j)<=obs)
    return {"matrix":[[a,b],[c,d]],"Pearson_chi2":float(pp),"Pearson_two_sided_asymptotic_P":x2p(float(pp)),
            "continuity_corrected_chi2":float(yy),"continuity_corrected_P":x2p(float(yy)),
            "Fisher_exact_two_sided_P":float(fisher)}


def cp(k,n):
    # Invert exact binomial tails via bisection, with no data beyond k/n.
    def find(fn,increasing):
        a,b=0.,1.
        for _ in range(62):
            m=(a+b)/2
            if (fn(m)<.025)==increasing:
                a=m
            else:
                b=m
        return (a+b)/2

    def tail(a,b,p):
        return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(a,b+1))
    lower=0. if k==0 else find(lambda p:tail(k,n,p),True)
    upper=1. if k==n else find(lambda p:tail(0,k,p),False)
    return lower,upper


def cp_indices(printed_point,L,U,candidates):
    solutions,point_solutions,interval_solutions = [],[],[]
    for n in candidates:
        for k in range(1,n):
            point_match=fit(100*k/n,printed_point,1)
            l,h=cp(k,n)
            ci_match=fit(100*l,L,1) and fit(100*h,U,1)
            if point_match: point_solutions.append([k,n])
            if ci_match: interval_solutions.append([k,n])
            if point_match and ci_match:
                solutions.append([k,n])
    return {"printed_percent":printed_point,"printed_CI_percent":[L,U],
            "point_only_candidates":point_solutions,"CI_only_candidates":interval_solutions,
            "point_and_CI_candidates":solutions}


out={}
# Wang et al. Orthopaedic Surgery, Table 4.
w_base=study_wald(.460,.182,1.584,1.108,2.264,6.369,.012)
w_frac=study_wald(2.088,.865,8.073,1.481,11.003,5.827,.016)
assert w_base["printed_upper_endpoint_overlaps_wald_envelope"] and w_base["printed_OR_overlaps_B_envelope"]
assert w_frac["printed_lower_endpoint_overlaps_wald_envelope"] and w_frac["printed_OR_overlaps_B_envelope"]
assert not w_frac["printed_upper_endpoint_overlaps_wald_envelope"]
assert fit(w_frac["Wald_P_from_printed_statistic"],.016)
se_min=sqrt(4/(17*(1-17/62)))
assert w_frac["max_log_wald_SE_from_CI_width_given_endpoint_rounding"]<se_min
lr_max=62/16*w_frac["max_log_OR_distance_right"]**2
lr_ci_min=(8.073-H)*exp(4*Z/sqrt(62))
assert lr_max<Z*Z and lr_ci_min>11.003+H
out["Wang_Table4_spinal_fracture"]={
  "ordinary_wald_check":w_frac,"largest_diameter_positive_control":w_base,
  "conditional_n":62,"conditional_events":17,
  "unit_binary_logistic_event_bound_min_model_based_SE":se_min,
  "unit_binary_logistic_upper_printed_CI_endpoint_profile_LR_max":lr_max,
  "ordinary_one_parameter_95_percent_LR_threshold":Z*Z,
  "unit_binary_logistic_min_95_profile_LR_upper_OR_endpoint":lr_ci_min
}
# Wang Table 2 and Discussion. First line non-recurrence, second recurrence.
bad=table_metrics(34,15,15,2)
replay=table_metrics(34,11,15,2)
assert sum(bad["matrix"][0])==49
assert sum(replay["matrix"][0])==45
assert 34+15==49 and 11+2==13
assert fit(replay["continuity_corrected_chi2"],.554) and fit(replay["Pearson_two_sided_asymptotic_P"],.274)
assert not fit(replay["continuity_corrected_P"],.274)
compression=table_metrics(22,23,3,14)
assert fit(compression["Pearson_chi2"],5.005) and fit(compression["Pearson_two_sided_asymptotic_P"],.025)
expansile=table_metrics(6,39,1,16)
assert fit(expansile["continuity_corrected_chi2"],.142) and fit(expansile["continuity_corrected_P"],.706)
paravertebral=table_metrics(2,43,0,17)
assert fit(paravertebral["continuity_corrected_chi2"],.006) and fit(paravertebral["continuity_corrected_P"],.938)
out["Wang_Table2_position"]={
  "nonrecurrence_n":45,"reported_position_row_sum_nonrecurrence":49,
  "consistent_candidate_arch_count_nonrecurrence":11,
  "percentage_compatibility_at_fixed_45": [k for k in range(46) if fit(100*k/45,24,0)],
  "as_printed_analysis":bad,"coherent_count_candidate_analysis":replay,
  "reported_test_chi2_P":[.554,.274],
  "positive_controls":{"compression_Pearson":compression,
    "expansile_continuity_corrected":expansile,"paravertebral_continuity_corrected":paravertebral}
}
# Original methods, published Results and consensus Section [60].
# Order TP, FP, FN, TN. Only aggregate compatibility, no matching of people.
matrices={"4_2_cm_single_threshold":[16,26,1,19],"combined_CT_predictors":[8,1,9,44]}
def metrics(z):
    tp,fp,fn,tn=z
    return [tp/(tp+fn),tn/(tn+fp),(tp+tn)/sum(z),tp/(tp+fp)]
threshold={k:metrics(v) for k,v in matrices.items()}
assert all(fit(x,t,1) for x,t in zip([100*v for v in threshold["4_2_cm_single_threshold"]],[94.1,42.2]))
assert all(fit(x,t,1) for x,t in zip([100*v for v in threshold["combined_CT_predictors"]],[47.1,97.8,83.9]))
assert sum([26,20,16])==62 and sum([6,5,6])==17
assert fit(73.66,73.7,1)
out["spinal_public_correlation_of_cohorts"]={
    "overlap_signals_in_both_Wang_2021": {"n":62,"recurrence":17,"no_recurrence":45,
         "surgery_total_in_TES_piecemeal_other_or_curettage_order":[26,20,16],
         "surgery_recurrence_in_same_order":[6,5,6],"reported_mean_followup_months":[73.66,73.7]},
    "if_same_TES_classification_overlap_upper_bound_between_2021_and_2022":26,
    "at_least_2022_not_matchable_to_2021_in_TES_class":54,
    "consensus_threshold_aggregate_controls":{"matrix_order":["TP","FP","FN","TN"],
        "metric_order":["sensitivity","specificity","accuracy","PPV"],"compatible_matrices":matrices,
        "replayed_metrics":threshold}
}
# He et al. 2019, European Radiology publisher and author abstract only.
acc={
 "CNN":(75.5,55.1,89.3),
 "CNN_plus_regression":(78.6,59.0,91.7),
 "radiologists":(64.3,44.1,81.4)}
sens={
 "CNN":(85.7,42.1,99.6),
 "CNN_plus_regression":(87.5,47.3,99.7),
 "radiologists":(58.3,27.7,84.8)}
a_check={k:cp_indices(*v,[28]) for k,v in acc.items()}
s_check={k:cp_indices(*v,range(1,29)) for k,v in sens.items()}
assert a_check["CNN"]["point_only_candidates"]==[] and a_check["CNN"]["CI_only_candidates"]==[[21,28]]
assert a_check["CNN_plus_regression"]["point_and_CI_candidates"]==[[22,28]]
assert a_check["radiologists"]["point_and_CI_candidates"]==[[18,28]]
assert [r["point_and_CI_candidates"] for r in s_check.values()]==[[[6,7]],[[7,8]],[[7,12]]]
cp_examples={str((k,n)):[100*x for x in cp(k,n)] for (k,n) in [(21,28),(22,28),(18,28),(6,7),(7,8),(7,12)]}
out["He_2019_published_one_decimal_percentage_grid"]={
    "n_test_printed":28,"accuracy_on_n28":a_check,"sensitivity_n1_through_28":s_check,
    "Clopper_Pearson_95percent_examples":cp_examples
}
# Wang Table 1: Discussion prose versus the printed two-year surgery aggregates.
surgery=[[20,15,10],[6,5,6]]
rown=[sum(row) for row in surgery]
coln=[sum(row[k] for row in surgery) for k in range(3)]
n=sum(rown)
chisq=sum((F(surgery[i][j])-F(rown[i]*coln[j],n))**2/F(rown[i]*coln[j],n)
          for i in range(2) for j in range(3))
p_chisq2=exp(-float(chisq)/2)
assert fit(float(chisq),1.122) and fit(p_chisq2,.571)
assert not fit(100*(surgery[1][1]+surgery[1][2])/(coln[1]+coln[2]),44,0)
assert not fit(100*surgery[1][0]/coln[0],30,0)
out["Wang_Table1_surgery_prose_comparison"]={
   "two_year_TES_recurrence":[surgery[1][0],coln[0]],
   "two_year_other_two_listed_groups_pooled_recurrence":[surgery[1][1]+surgery[1][2],coln[1]+coln[2]],
   "discussion_percent_non_total_then_TES":[44,30],
   "Table1_3way_Pearson_chi2":float(chisq),"Table1_3way_Pearson_df2_P":p_chisq2}
out["Wang_Table2_position"]["CT_text_vs_table_paravertebral_mass_P"]={
   "Results_prose":.539,"Table2":.938,"adjacent_bony_septa_Table2":.539,
   "paravertebral_continuity_corrected":paravertebral["continuity_corrected_P"]}

print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
