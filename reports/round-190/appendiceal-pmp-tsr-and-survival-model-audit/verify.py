#!/usr/bin/env python3
"""Offline checks of aggregate printed values; no clinical rows or network."""
from fractions import Fraction as Q
from math import comb, erfc, gcd, log, sqrt
import json

def round_window(value,printed,tolerance):
    return printed-tolerance <= value < printed+tolerance

def fisher(a,b,c,d):
    N,M,K=a+b+c+d,a+c,a+b
    numerator={x:comb(M,x)*comb(N-M,K-x)
               for x in range(max(0,K-(N-M)),min(M,K)+1)}
    return Q(sum(w for w in numerator.values() if w<=numerator[a]),comb(N,K))

def quantile_joint_grid(n, max_deaths, max_censors, windows):
    """Event-before-censor convention at ties; ties can be split mathematically.
    A path is an ordered sequence of aggregate risk-set sizes, not case histories.
    Check each milestone immediately after the last death at or before it.
    Trailing censors can be assigned before the next death without changing S.
    Windows in units 1/2000, inclusive lower, exclusive upper; each window's
    width is smaller than the smallest death decrement inside the window.
    """
    counts=[0]*len(windows)
    terminal_mark_summaries=set()

    def walk(deaths, censors, num, den, stage, marks):
        lower,upper=windows[stage]
        if num*2000 < lower*den:
            return
        if num*2000 < upper*den:
            counts[stage]+=1
            mm=marks+((deaths,censors),)
            if stage+1==len(windows):
                terminal_mark_summaries.add(mm)
                return
            return walk(deaths,censors,num,den,stage+1,mm)
        if deaths==max_deaths:
            return
        for newc in range(censors,max_censors+1):
            risk=n-deaths-newc
            if risk<=0:
                break
            a,b=num*(risk-1),den*risk
            d=gcd(a,b)
            walk(deaths+1,newc,a//d,b//d,stage,marks)
    walk(0,0,1,1,0,())
    return {
        "partial_risk_orders_by_milestone": counts,
        "compatible_risk_orders_through_last_mark_event": counts[-1],
        "unique_aggregate_mark_count_combinations": len(terminal_mark_summaries),
        "event_count_ranges": [[min(x[i][0] for x in terminal_mark_summaries),
                            max(x[i][0] for x in terminal_mark_summaries)] for i in range(len(windows))],
        "smallest_additional_deaths_between_marks": [
            min(s[i+1][0]-s[i][0] for s in terminal_mark_summaries)
            for i in range(len(windows)-1)],
    }

def wald_p(hr,lo,hi):
    se=log(hi/lo)/(2*1.96)
    return erfc(abs(log(hr)/se)/sqrt(2))

def diagnostic_options():
    out=[]
    R=lambda num,den,m:round_window(Q(num,den),Q(m),Q(1,2000))
    for pos,neg in [(36,14),(14,36)]:
        for tp in range(pos+1):
            for tn in range(neg+1):
                if R(tp,pos,".500") and R(tn,neg,".929"):
                    out.append({"outcome_positive":pos, "outcome_negative":neg, "tp":tp,
                                "tn":tn,"predicted_positive_n":tp+neg-tn})
    return out

domestic_ci=[Q("10.4"),Q("11.5")]
domestic_median=Q("12.7")
grid=quantile_joint_grid(30,21,9,[(1209,1211),(645,647),(553,555)])
assert grid["compatible_risk_orders_through_last_mark_event"]==51
assert grid["smallest_additional_deaths_between_marks"]==[7,1]
pairs={"sex":[11,5,8,6],"age_group":[12,5,7,6],
       "prior_history":[18,8,1,3],"grade":[15,0,4,11],"vascular":[1,3,18,8],
       "nerve":[0,3,19,8],"nodal":[2,2,17,9],"PCI":[12,8,7,3],"CC":[5,7,14,4]}
jiao_training_a=[945,823,736]
jiao_training_b=[987,890,868]
jiao_test=[922,929,843]
diff=[Q(b-a,1000) for a,b in zip(jiao_training_a,jiao_training_b)]
out={
    "ma_2020":{
        "published_median_and_interval_months":[float(domestic_median),[float(x) for x in domestic_ci]],
        "printed_median_minus_upper_endpoint_months":float(domestic_median-domestic_ci[1]),
        "rounding_robust_separation_months":float(domestic_median-domestic_ci[1]-Q(".1")),
        "groups_median_and_ci_centers_months":[[19.4,(3+35.9)/2],[12.6,(.7+24.5)/2]],
        "logrank_P_for_printed_statistic_if_df1":erfc(sqrt(3.996/2)),
        "fisher_two_sided_controls_in_table_2":{k:float(fisher(*v)) for k,v in pairs.items()},
        "joint_ordinary_km_grid_from_public_event_budget":grid,
    },
    "ma_2021":{
        "fixed_point_ordinary_count_options_from_Se_Sp":diagnostic_options(),
        "TSR_Cox_log_Wald_P_from_printed_HR_CI":wald_p(2.55,1.286,5.058),
        "hypothesis_same_exit_clock_ordinary_duration_median":{
            "earliest_ordinary_42_month_median_after_rounding":41.95,
            "count_remaining_under_observation_min_when_t_below_median":25,
            "ordinary_KM_lower_if_same_analysis_at_24_and_36_months":.5,
        },
    },
    "jiao_2026":{
        "training_AUC_abstract_and_results":[v/1000 for v in jiao_training_a],
        "training_AUC_discussion":[v/1000 for v in jiao_training_b],
        "validation_AUC_results_and_discussion":[v/1000 for v in jiao_test],
        "training_difference":[float(v) for v in diff],
        "training_minimum_separation_allowing_nearest_3_decimals":[float(v-Q(1,1000)) for v in diff],
        "total_single_center_n":107+46,"training_n":107,"validation_n":46,
    }
}
assert diagnostic_options()==[{"outcome_positive":36,"outcome_negative":14,
                            "tp":18,"tn":13,"predicted_positive_n":19}]
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
