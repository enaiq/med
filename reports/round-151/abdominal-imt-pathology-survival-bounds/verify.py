#!/usr/bin/env python3
"""Run a bounded IMT audit from published aggregate fields only."""
import json
from fractions import Fraction as F
from math import exp, log, sqrt
from statistics import NormalDist

def out_num(x):
    return round(float(x), 10)

def diameter_count_mean_bounds(rounded, use_median):
    n = 13
    a, b = (F("2.5"), F("19.5")) if rounded else (F(2), F(20))
    lo, hi = (F("6.55"), F("6.65")) if rounded else (F("6.6"),F("6.6"))
    count = 6 if use_median else 0
    med = (F("6.45") if rounded else F("6.5")) if count else F(0)
    r = n - 2 - count
    def free(m):
        return (n*m-a-b-count*med)/r
    # Sufficient KKT signs for every admissible m by affine monotonicity.
    assert a <= free(lo) <= free(hi) <= (med if count else b)
    assert free(lo) < lo and free(hi) < hi
    m = hi  # derivative of the relaxed population variance is 2*(free(m)-m).
    h = free(m)
    ss = (a-m)**2+(b-m)**2+count*(med-m)**2+r*(h-m)**2
    return {"squared_deviations_lower":out_num(ss),
            "population_sd_lower":out_num(sqrt(ss/n)),
            "sample_sd_lower":out_num(sqrt(ss/(n-1)))}

def fraction_pairs(limit,pct_published):
    a,b=(F(pct_published)-F(".05"))/100,(F(pct_published)+F(".05"))/100
    return sum(a<=F(k,n)<=b for n in range(1,limit+1) for k in range(n+1))

def logistic(x):
    return 1/(1+exp(-x))

def os_ci_bounds(y,s,ll,uu,n):
    a,b=float(s-F(".005")),float(s+F(".005"))
    floor_se=sqrt(b*(1-b)/n)
    z=NormalDist().inv_cdf(.975)
    upper_plain=b-z*floor_se
    upper_log=b*exp(-z*floor_se/b)
    # For S > 1/2, S(1-S) and -S*log(S) decrease.
    upper_loglog=exp(log(b)*exp(z*floor_se/(-a*log(a))))
    upper_logit=logistic(log(b/(1-b))-z*floor_se/(a*(1-a)))
    tops=[upper_plain,upper_log,upper_loglog,upper_logit]
    assert max(tops) < ll-F(".005")
    return {
        "year":y,"printed_survival":out_num(s),"printed_ci":[out_num(ll),out_num(uu)],
        "printed_lower_endpoint_rounding_floor":out_num(ll-F(".005")),
        "greenwood_se_lower":out_num(floor_se),
        "upper_bounds_for_lower_ci_endpoint":{
            k:out_num(v) for k,v in zip(("identity","log","log_minus_log","logit"),tops)}
    }

def reachable(seed,lower,n):
    # Abstract support only; no patient times or trajectories are read or exported.
    levels=[set() for _ in range(n+1)]
    for r,s in seed:
        levels[r].add(s)
    for r in range(n,1,-1):
        for s in levels[r]:
            if s < lower:
                continue
            levels[r-1].add(s)
            decline=s*(r-1)/r
            if decline>=lower:
                levels[r-1].add(decline)
    return {(r,s) for r in range(1,n+1) for s in levels[r]}

def main():
    result = {}
    d = {("rounded_" if r else "exact_")+("with_median" if m else "range_only"):
         diameter_count_mean_bounds(r,m) for r in (False,True) for m in (False,True)}
    assert d["rounded_with_median"]["population_sd_lower"]>3.85
    assert d["rounded_range_only"]["population_sd_lower"]<3.85
    assert d["rounded_range_only"]["sample_sd_lower"]>3.85
    s100=fraction_pairs(13,"12.7")
    assert s100==0
    result["abdominal_imt_2016"]={
        "diameter_cm_printed":{"n_hypothesis":13,"min":2,"max":20,"mean":6.6,"plus_minus":3.8,"median":6.5},
        "display_rounding_sd_ceiling":3.85,
        "diameter_rounding_sensitivity":d,
        "s100_printed_percent":12.7,
        "s100_candidate_pairs_for_patient_denominators_1_to_13":s100,
        "same_text_controls_recomputed_percent":{"6_of_11":out_num(F(600,11)),"5_of_8":out_num(F(500,8))}
    }
    p=[(1,F(".96"),F(".93"),F(".99")),(3,F(".85"),F(".76"),F(".93")),(5,F(".77"),F(".66"),F(".88"))]
    one_r=[r for r in range(2,31) if F(".955")<=F(r-1,r)<=F(".965")]
    assert one_r==list(range(23,29)) and 1-F(2,30)<F(".955")
    n=30
    seed={(n,F(1))}
    support=[]
    for y,point,_,_ in p:
        a,b=point-F(".005"),point+F(".005")
        seed={(r,s) for r,s in reachable(seed,a,n) if a<=s<=b}
        support.append({"year":y,"reachable_distinct_risk_survival_states":len(seed)})
    assert [row["reachable_distinct_risk_survival_states"] for row in support]==[147,1632,3089]
    z=NormalDist().inv_cdf(.975)
    one_plain,one_log=[],[]
    for r in one_r:
        s=F(r-1,r)
        se=float(s)/sqrt(r*(r-1))
        one_plain.append(float(s)-z*se)
        one_log.append(float(s)*exp(-z*se/float(s)))
    result["fudan_adult_imt_os"]={
        "population":n,
        "bounds_by_endpoint":[os_ci_bounds(*row,n) for row in p],
        "one_year_if_ordinary_km":{
            "event_count":1,"risk_min":min(one_r),"risk_max":max(one_r),
            "upper_bound_plain_ci_lower_endpoint":out_num(max(one_plain)),
            "upper_bound_log_ci_lower_endpoint":out_num(max(one_log))
        },
        "joint_point_support_abstract_states_retaining_risk":support,
    }
    result["cohort_and_assay_controls"]={
        "jilin_sections_3_1_and_3_4":{"all":26,"surgery":24,
          "postoperative_recurrence_percent":out_num(F(500,24)),
          "all_cause_death_percent":out_num(F(300,26)),
          "last_follow_up_count_sum":20+3+3},
        "pumch_table1_and_sections_3_2_3_3":{"n_all":72,"n_resected":65,
          "postoperative_recurrence_metastasis_percent":out_num(F(1100,65)),
          "ihc_tested":66,"ihc_positive":30,
          "ihc_positive_percent_recomputed":out_num(F(3000,66)),
          "abstract_fusion_count_as_printed":30,
          "fudan_referenced_alk_positive_percent_recomputed":out_num(F(2200,27)),
          "absolute_rate_gap_from_the_numerators_pp_descriptive_only":out_num(F(2200,27)-F(3000,66))}
    }
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
