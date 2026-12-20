#!/usr/bin/env python3
"""Recreate selected published aggregate checks for Parkinson gait/falls studies."""
from fractions import Fraction as F
from json import dumps
from math import ceil, erfc, exp, lgamma, log, sqrt
from statistics import NormalDist
from pathlib import Path
from sys import argv

def R(x):
    return round(float(x),12)

def chi_tail(x, df):
    z = x / 2
    if df % 2:
        a, p = .5, erfc(sqrt(z))
    else:
        a, p = 1., exp(-z)
    while a < df/2:
        p += exp(-z + a*log(z) - lgamma(a+1))
        a += 1
    return p

def near(x, digits):
    t=F(x)*10**digits + F(1,2)
    return F(t.numerator//t.denominator, 10**digits)

def normal_tail(z):
    return erfc(abs(z)/sqrt(2))

def nearest_interval(x, step=.0005):
    return [x-step,x+step]

def check_tail(x,df):
    lo,hi=nearest_interval(x)
    return {"df":df,"P_center":R(chi_tail(x,df)),
        "P_interval_with_statistic_rounding":[R(chi_tail(hi,df)),R(chi_tail(lo,df))]}

def logistic_info_bound():
    n, event=208,98
    L,U=1.349,3.376
    z=NormalDist().inv_cdf(.975)
    inferred=log(U/L)/(2*z)
    inferred_hi=log((U+.0005)/(L-.0005))/(2*z)
    regular=4/sqrt(n)
    with_events=2/sqrt(event*(n-event)/n)
    assert inferred_hi < regular <= with_events
    return {"people":n,"printed_event_count":event,
       "printed_0_1_feature":"visuospatial dysfunction","printed_OR":2.134,"printed_CI":[L,U],
       "CI_geometric_center":R(sqrt(L*U)),"SE_from_CI_under_standard_Wald":R(inferred),
       "SE_max_from_CI_allow_rounding":R(inferred_hi),
       "standard_model_binary_SE_lower_bound":R(regular),
       "standard_model_binary_bound_using_event_count":R(with_events),
       "least_n_allowed_by_loose_n_over_16_bound":ceil(16/inferred_hi**2),
       "conditional_HL_tail": [check_tail(2.635,i) for i in (4,5)],
       "printed_HL_P":.642,"printed_HL_chi_square":2.635,
       "reported_positive_count_as_fraction":R(F(98,208))}
    
def zhao_threshold():
    pos,neg=132,218
    def valid(k,n,a):
        return near(F(100*k,n),2)==F(a)
    t=[k for k in range(pos+1) if valid(k,pos,"75.76")]
    n=[k for k in range(neg+1) if valid(k,neg,"73.85")]
    assert len(t)==len(n)==1
    tp,tn=t[0],n[0]
    fp,fn=neg-tn,pos-tp
    data={
        "Sensitivity %":F(100*tp,pos),"Specificity %":F(100*tn,neg),
        "PPV %":F(100*tp,tp+fp),"NPV %":F(100*tn,tn+fn),
        "Accuracy %":F(100*(tp+tn),pos+neg),
        "LR+":F(tp,pos)/F(fp,neg),"LR-":F(fn,pos)/F(tn,neg)}
    printed={
        "Sensitivity %":"75.76","Specificity %":"73.85",
        "PPV %":"63.69","NPV %":"83.42","Accuracy %":"74.57","LR+":"2.9","LR-":"0.33"}
    pairs={key:{"as_printed":printed[key],"recomputed":R(data[key])} for key in data}
    assert all(near(data[k],len(printed[k].split(".")[1]))==F(printed[k]) for k in data)
    return {"positives":pos,"negatives":neg,"TP":tp,"TN":tn,"rates":pairs}

def zhao():
    folds=[[.839,.737,.941],[.687,.543,.831],[.678,.790,.902],[.763,.647,.879],[.801,.681,.921]]
    inside=[lo<=c<=hi for c,lo,hi in folds]
    assert inside==[True,True,False,True,True]
    return {
        "five_folds_point_lower_upper":folds,"five_folds_point_inside_native_row_interval":inside,
        "folds_smallest_printed_point":min(v[0] for v in folds),
        "main_text_fold_range":[.687,.839],
        "third_fold_gap_center":R(.790-.678),"third_fold_min_gap_with_rounding":R(.7895-.6785),
        "third_fold_CI_center":R((.790+.902)/2),
        "HL_reported":[13.510,8,.182],"HL_fixed_df_calculation":check_tail(13.510,8),
        "depression_B_SE_P":[.646,.329,.028],
        "depression_same_B_and_SE_normal_Wald":{
            "P_center":R(normal_tail(.646/.329)),
            "P_range_allow_rounding":[R(normal_tail(.6465/.3285)),R(normal_tail(.6455/.3295))],
            "SE_from_reported_OR_CI":R(log(3.352/1.085)/(2*NormalDist().inv_cdf(.975)))},
        "threshold_metrics_control_from_Table_4":zhao_threshold(),
    }

def pearson(both,counts):
    a,c=counts;n,m=both;b,d=n-a,m-c;N=n+m
    det=abs(a*d-b*c)
    den=n*m*(a+c)*(b+d)
    plain=N*(det**2)/den
    corrected=N*max(0,det-N/2)**2/den
    return {"uncorrected_chi_square":R(plain),"uncorrected_P":R(chi_tail(plain,1)),
            "yates_chi_square":R(corrected),"yates_P":R(chi_tail(corrected,1))}

def wang():
    tab={
        "Anxious mood":{"total":212,"cells":[[72,"48.00"],[140,"34.74"]],"P":".006"},
        "Daytime sleepiness":{"total":335,"cells":[[116,"77.33"],[219,"54.34"]],"P":"<.001"},
        "Sleep problems (axis control)":{"total":357,"cells":[[234,"58.06"],[123,"82.00"]],"P":"<.001"},
        "Asymptomatic OH (axis control)":{"total":100,"cells":[[58,"14.39"],[42,"28.00"]],"P":"<.001"}}
    m=[403,150]
    rows={}
    for k,v in tab.items():
        a=v["cells"]
        def matches(order):
            return sum(near(F(100*x,d),2)==F(s) for (x,s),d in zip(order,m))
        normal,reverse=matches(a),matches(a[::-1])
        best=a if normal>=reverse else a[::-1]
        rows[k]={**v,"as_printed_axis_matches":normal,"opposite_axis_matches":reverse,
            "total_closure":sum(x[0] for x in a)==v["total"],
            "row_count_percents_with_correctly_matched_table_axes":[R(F(100*x[0],d)) for x,d in zip(best,m)],
            "ordinary_two_group_tests_given_axis_choice":pearson(m,[x[0] for x in best])}
    assert list((x["as_printed_axis_matches"],x["opposite_axis_matches"]) for x in rows.values())==[(0,2),(0,2),(2,0),(2,0)]
    return {"table_denominators":m,"observed_event_counts":[68,31],
        "fixed_36_month_followup_or_event":True,
        "crude_proportions_and_KM_control_at_36_months":[R(F(68,403)),R(F(31,150))],
        "random_internal_development_partition":[283,120],"external_population":150,
        "compared_model_1_and_model_2_internal_C":[.763,.768],
        "rows":rows}

def others():
    return {
        "Gan2021_cross_sectional_source":{"registration":"NCT03026595","screened":838,
            "listed_exclusions":[3,1,6],"minimum_remaining_if_these_exhaust_exclusions":838-3-1-6,
            "analysis_reported":827,"FOG_count":245,"point_prevalence_from_reported_analysis":R(F(245,827))},
        "Xu2021_Xiangya_longitudinal":{
            "baseline":983,"discontinued":16,"complete":967,"FOG_positive_negative":[255,712],
            "split_training_held_out":[773,194],"training_pos_neg":[204,569],
            "held_out_pos_neg":[255-204,712-569],
            "observed_one_year_proportion":R(F(255,967)),
            "enrolment_follow_up_years":1,"published_risk_clock":"reported baseline disease duration + 1 year",
            "ROC_evaluation_times_years_on_published_disease_duration_clock":[5,7,10],
            "external_label_role":"same hospital random holdout"},
    }
def main():
    return {"Ji2023_Tianjin_official_abstract":logistic_info_bound(),
        "Zhao2022_outcomes":zhao(),"Wang2026_first_fall":wang(),**others()}
    
if __name__=="__main__":
    serial=dumps(main(),indent=2,sort_keys=True,ensure_ascii=False)+"\n"
    if "--check" in argv:
        if Path(__file__).with_name("results.json").read_bytes()!=serial.encode():
            raise SystemExit("results.json differs")
    else:
        print(serial,end="")

