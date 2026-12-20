#!/usr/bin/env python3
"""Desmoid source audit from published aggregates, with synthetic score controls."""
from fractions import Fraction
from decimal import Decimal, ROUND_HALF_UP
from itertools import combinations
from math import comb, erfc, exp, floor, log, sqrt
import json

def approx(x):
    return round(float(x), 12)

def shown(x, places):
    if isinstance(x, Fraction):
        x = Decimal(x.numerator) / Decimal(x.denominator)
    else:
        x = Decimal(str(x))
    return str(x.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))

def fisher(a,n,c,m):
    t=a+c
    w=[comb(n,x)*comb(m,t-x) for x in range(max(0,t-m),min(n,t)+1)]
    observed=comb(n,a)*comb(m,c)
    assert sum(w)==comb(n+m,t)
    return Fraction(sum(v for v in w if v<=observed),sum(w))

def stats(a,n,c,m):
    b,d=n-a,m-c
    denom=n*m*(a+c)*(b+d)
    cross=abs(a*d-b*c)
    x=Fraction((n+m)*cross**2,denom)
    x_yates=Fraction(n+m,denom)*max(0,cross-Fraction(n+m,2))**2
    return {
      "cases_and_totals":[a,n,c,m],
      "group_percentages":[approx(Fraction(100*a,n)),approx(Fraction(100*c,m))],
      "pearson_chi_squared":approx(x),"pearson_p":approx(erfc(sqrt(x/2))),
      "yates_chi_squared":approx(x_yates),"yates_p":approx(erfc(sqrt(x_yates/2))),
      "fisher_p":approx(fisher(a,n,c,m))}

def cox_demo():
    # Every event in group zero. Tuples are synthetic risk-set sizes and
    # event counts (not study subjects or any reconstruction).
    templates=[(5,4,2),(3,2,1),(2,1,1)]
    tests=[-5,-2,0,2,5]
    br=[]; ef=[]
    for beta in tests:
        e=exp(beta)
        br.append(approx(-sum(d*r1*e/(r0+r1*e) for r0,r1,d in templates)))
        ef.append(approx(-sum(r1*e/(r0+r1*e-j)
                              for r0,r1,d in templates for j in range(d))))
    assert all(x<0 for x in br+ef)
    assert sorted(br,reverse=True)==br and sorted(ef,reverse=True)==ef
    finite_two_sided=[approx(1-2*exp(x)/(1+exp(x))) for x in (-2,0,2)]
    # The symmetric event tie in the last line contains one event in each group.
    assert finite_two_sided[0]>0==finite_two_sided[1]>finite_two_sided[2]
    return {"synthetic_only":True,"beta_values":tests,"breslow_scores":br,
            "efron_scores":ef,"no_exposed_in_any_event_risk_set_score":0,
            "shared_risk_with_exposed_at_zero_events":"strictly_decreasing",
            "symmetric_control_beta_values":[-2,0,2],"symmetric_control_breslow_scores":finite_two_sided}

def wald_rows(h,l,u):
    eps=.0005
    center=sqrt(l*u)
    r=[sqrt((l-eps)*(u-eps)),sqrt((l+eps)*(u+eps))]
    se=log(u/l)/3.92
    return {"published_hr_and_ci":[h,l,u],"geometric_ci_midpoint":approx(center),
            "possible_geometric_midpoint_with_rounding":[approx(x) for x in r],
            "ordinary_log_wald_interval_possible_at_display_precision":
               max(h-eps,r[0]) <= min(h+eps,r[1]),
            "normal_two_sided_p_from_printed_hr_and_ci_width":approx(erfc(abs(log(h)/se)/sqrt(2)))}

def possible_event_counts(n, survival_lower, survival_upper):
    # One initial cohort, standard equal-weight right-censored KM,
    # no delayed entries. A tied failure block is algebraically the
    # product of adjacent one-failure terms; possible ranks suffice.
    counts={}
    for e in range(n+1):
        for at_event in combinations(range(1,n+1),e):
            s=Fraction(1)
            for k in at_event:
                s*=Fraction(k-1,k)
            if survival_lower <= s < survival_upper:
                counts[e]=counts.get(e,0)+1
    return counts

def check():
    wall,cav=66,47
    total=wall+cav
    assert total==113
    res=stats(10,wall,2,cav)
    dis=stats(2,wall,10,cav)
    z={"printed_version_results_abdominal_wall_then_cavity":res,
       "printed_version_discussion_abdominal_wall_then_cavity":dis,
       "crude_risk_ratio_cavity_over_wall_results":approx(Fraction(2*wall,10*cav)),
       "crude_risk_ratio_cavity_over_wall_discussion":approx(Fraction(10*wall,2*cav)),
       "discussion_printed_intra_abdominal_recurrence_pct":23.1,
       "discussed_intra_abdominal_recurrence_pct_recomputed":approx(Fraction(1000,47)),
       "preprint_total_recurrences":{"n":total,"events":12,"abstract_pct":10.2,
          "printed_10_year_rfs":89.8,
          "crude_pct":approx(Fraction(1200,total)),"ten_year_rfs_complement_pct":10.2},
       "preprint_model_recurrent_over_primary":{"printed_hr_and_ci":[3.557,.985,12.850],"printed_p":.063,
          "reported_baseline_recurrent_group_n":12,"reported_new_recurrences_in_that_group":0,
          "risk_set_theorem_demo":cox_demo()},
       "preprint_aggregate_baseline_status_control":stats(9,wall,3,cav),
       "preprint_model_covariate_location_cavity_over_wall":{
          "unadjusted_hr_and_ci":[4.026,1.397,18.013],
          "adjusted_hr_and_ci":[8.407,1.649,42.865],
          "adjusted_wald_control":wald_rows(8.407,1.649,42.865)}}
    assert shown(z["preprint_aggregate_baseline_status_control"]["yates_p"],3)=="0.356"
    assert z["crude_risk_ratio_cavity_over_wall_results"]<1<z["crude_risk_ratio_cavity_over_wall_discussion"]
    assert shown(dis["group_percentages"][1],2)=="21.28"
    peng_base=stats(1,27,13,54); peng_outcome=stats(2,27,21,54)
    assert shown(peng_base["yates_chi_squared"],3)=="3.897"
    assert shown(peng_base["yates_p"],3)=="0.048"
    assert shown(peng_outcome["pearson_chi_squared"],3)=="8.774"
    assert shown(peng_outcome["pearson_p"],3)=="0.003"
    p={"site_with_admission_recurrence":peng_base,"site_with_postoperative_recurrence":peng_outcome,
       "overall_recurrence":{"n":81,"events":23,"crude_pct":approx(Fraction(2300,81))},
       "split_by_admission_status_postoperative_recurrence":stats(16,67,7,14),
       "table_1_printed_statistics":{
          "admission_recurrence":{"chi_squared":3.897,"p":.048,"extra_then_abdominal_pcts":[24.1,3.7]},
          "postop_recurrence":{"chi_squared":8.774,"p":.003,"extra_then_abdominal_pcts":[38.9,7.4]}},
       "rfs_reports":{"year_1_and_3_entire_cohort":[89.8,73.8],"month_12_36_later_paragraph_group_unspecified":[92.3,76.5]},
       "recurrent_unadjusted_results":wald_rows(2.741,1.122,6.697),
       "recurrent_unadjusted_discussion":wald_rows(2.741,1.127,6.729),
       "adjusted_extremity_control":wald_rows(2.899,1.274,6.598),
       "adjusted_continuous_size_control":wald_rows(1.283,1.125,1.463)}
    assert 16+7 == 2+21 == 23
    assert p["recurrent_unadjusted_results"]["ordinary_log_wald_interval_possible_at_display_precision"]
    assert not p["recurrent_unadjusted_discussion"]["ordinary_log_wald_interval_possible_at_display_precision"]
    assert p["adjusted_extremity_control"]["ordinary_log_wald_interval_possible_at_display_precision"]
    a,b,s=21,6,26
    shen={"initial_surgery_n":s,"initial_observation_n":3,"ever_cross_over_from_observation_n":1,
        "printed_complete_and_incomplete_counts":[a,b],"printed_pct":[80.77,19.23],
        "printed_count_sum":a+b,
        "percentage_of_printed_incomplete_count":approx(Fraction(100*b,s)),
        "integer_count_at_printed_incomplete_pct":
           [j for j in range(s+1) if shown(Fraction(100*j,s),2)=="19.23"],
        "reported_outcome_comparison":{"complete":[6,21],"incomplete":[2,5],
           "cases_and_totals_initial_surgery":[6+2,21+5],"all_progressions":8+3}}
    assert shen["integer_count_at_printed_incomplete_pct"]==[5]
    assert shen["reported_outcome_comparison"]["cases_and_totals_initial_surgery"]==[8,26]
    positive=possible_event_counts(10,Fraction(2775,10000),Fraction(2785,10000))
    max_r0=floor(138*(1-Fraction(9425,10000)))
    accepted=[[e,12-e] for e in sorted(positive) if 0<=12-e<=max_r0]
    assert sorted(positive)==[3,4,5,6] and max_r0==7 and accepted==[[5,7],[6,6]]
    sun={"cohort_n":148,"recurrences_within_three_years":12,
         "overall_rfs_pct":88.7,"endpoint_complement_pct":11.3,"crude_recur_pct":approx(Fraction(1200,148)),
         "margin_r1_n":10,"margin_r1_rfs_pct":27.8,"margin_r0_n":138,"margin_r0_rfs_pct":94.3,
         "margin_r1_possible_event_counts":sorted(positive),"margin_r0_max_event_count":max_r0,
         "margin_r1_r0_necessary_split_candidates_only":accepted}
    zhang={"n":80,"surgery_category_counts":[4,69,5,2],"recurrences":3,
           "recurrence_percentage_1_place":shown(Fraction(300,80),1),"printed_multivariable_p":.011}
    assert sum(zhang["surgery_category_counts"])==80 and zhang["recurrence_percentage_1_place"]=="3.8"
    return {"zhou_113":z,"peng_81":p,"shen_29":shen,"sun_148_endpoint_control":sun,"zhang_80_abstract_control":zhang,
      "wilkinson_citation":{"n":50,"disease_free_at_end":46,
        "wilkinson_original_median_follow_up_years":6,"wilkinson_original_median_disease_free_survival_years":5,
        "zhou_both_versions_attributed_median_follow_up_years":5}}

if __name__=="__main__":
    print(json.dumps(check(),indent=2,ensure_ascii=False,sort_keys=True))
