#!/usr/bin/env python3
"""Offline checks from published aggregate PMGCT statistics only."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from math import ceil, floor, log, sqrt
from statistics import NormalDist
import json

# Zheng 2023 Chinese Journal of Lung Cancer, p.195, section 2.1.
DSS={
 "3yr":("0.846","0.822","0.870"),
 "5yr":("0.836","0.811","0.861"),
 "8yr":("0.833","0.808","0.858"),
}
N=347
D=29 # All deaths, Table 1, so a cause-specific event count cannot exceed it.
PERCENT_UNIT=F(1,1000)
Z=NormalDist().inv_cdf(0.975)

def rbin(s):
    # Printed proportions rounded to one decimal percentage point.
    a=F(s)
    return a-PERCENT_UNIT/2,a+PERCENT_UNIT/2

def printed(s):
    return str(Decimal(str(float(s)*100)).quantize(Decimal("0.1"),rounding=ROUND_HALF_UP))

def as_f(lo,hi):
    return [str(lo),str(hi)]

def event_bounds():
    low3,high3=rbin(DSS["3yr"][0])
    low5,high5=rbin(DSS["5yr"][0])
    low8,high8=rbin(DSS["8yr"][0])
    # First post-5-year event has r at risk. s5-s8 >= s5/r.
    # The minimum s5/(s5-s8) is at the largest s5 and smallest s8.
    r_needed=ceil(high5/(high5-low8))
    # Earlier KM at 5 years >= r/(r+D5); D5 <= all deaths minus 1.
    r_possible=floor((D-1)*high5/(1-high5))
    min_d5=ceil((1-high5)/(high5-low8))
    # Here r is just before the first late event. Earlier denominators
    # contain at least r plus the earlier deaths not yet occurred.
    # S5 / S3 >= r/(r+D35). Then at t=3 there are at least r+D35 still
    # at risk, so S3 >= (r+D35)/(r+D35+D3).
    pop35_min=ceil(r_needed*(low3/high5-1))
    d3_min=ceil((r_needed+pop35_min)*(1-high3)/high3)
    assert r_needed==210 and r_possible==143 and min_d5+1==42
    assert pop35_min==3 and d3_min==39
    return {
      "assumption":"One unweighted fixed-entry Kaplan-Meier cohort for each printed point, with at least the same definitions and total number of deaths as Table 1.",
      "rounding_intervals":{a:as_f(*rbin(b[0])) for a,b in DSS.items()},
      "late_risk_set_min_from_5_to_8_points":r_needed,
      "late_risk_set_max_from_5_point_and_all_deaths":r_possible,
      "max_5_to_8_survival_drop_after_rounding":float(high5-low8),
      "max_deaths_through_5yr_if_points_differ":D-1,
      "minimum_deaths_through_5yr":min_d5,
      "minimum_through_8yr_from_only_5_and_8yr":min_d5+1,
      "minimum_3_to_5yr_conditioning_on_late_risk_min":pop35_min,
      "minimum_through_3yr_conditioning_on_later_risk_min":d3_min,
      "minimum_through_8yr_using_3_5_8yr":d3_min+pop35_min+1,
    }

def binom_wald(s,n):
    s=float(s)
    w=Z*sqrt(s*(1.0-s)/n)
    return (s-w,s+w)

def ci_results():
    out={}
    for k,(s,L,U) in DSS.items():
        sf=float(s)
        a,b=binom_wald(sf,845)
        # Greenwood tied events expand exactly to one-at-a-time terms.
        # r_i <= N*S_prev gives G>= (1/S-1)/N.
        # Also set x_i=-log(1-1/r_i). Each G term=2cosh(x_i)-2>=x_i^2.
        # Cauchy gives G>=(-log S)^2/D if total cause-specific events <=D.
        bin_se=sqrt(sf*(1-sf)/N)
        event_se=sf*(-log(sf))/sqrt(D)
        printed_halfw=(F(U)-F(L))/2
        center_l,center_u=rbin(s)
        nums=[]
        for count in range(846):
            c=F(count,845)
            if center_l<=c<=center_u:
                al,au=binom_wald(c,845)
                nums.append({"k":count,"printed_limits_pct":[printed(al),printed(au)],
                             "matches_both_original_limits_as_integer_fraction":(printed(al),printed(au))==(printed(F(L)),printed(F(U)))})
        out[k]={"printed_point":s,"printed_CI":[L,U],"printed_CI_half_width_pp":100*float(printed_halfw),
                "conditional_greenwood_SE_min_using_N_only":bin_se,
                "conditional_greenwood_95_linear_half_width_min_pp_using_N_only":100*Z*bin_se,
                "conditional_greenwood_SE_min_using_deaths":event_se,
                "conditional_greenwood_95_linear_half_width_min_pp_using_deaths":100*Z*event_se,
                "conditional_simple_binomial_limits_n845_at_printed_s":[a,b],
                "conditional_simple_binomial_limits_n845_at_printed_s_pct":[printed(a),printed(b)],
                "integer_count_candidates_n845_with_point_rounding":nums,
                "minimum_binomial_N_nominal_midpoint_and_half_width":float(Z*Z*sf*(1-sf)/(float(printed_halfw)**2))}
        assert (printed(a),printed(b))==(printed(F(L)),printed(F(U)))
    exact_center_n=[n for n in range(1,1463) if all(
        tuple(printed(q) for q in binom_wald(F(s),n))==(printed(F(L)),printed(F(U))) for s,L,U in DSS.values())]
    assert exact_center_n==list(range(834,878))
    assert not out["5yr"]["integer_count_candidates_n845_with_point_rounding"][0]["matches_both_original_limits_as_integer_fraction"]
    return {"each":out,"fixed_printed_center_n_search_upper":1462,"n_matching_all_6_clinical_print_endpoints":exact_center_n}

def main():
    qitrain,qival=635,210
    tab1_unknown=(40,5)
    out={
       "zheng": {"cn_abstract_n":347,"en_abstract_n":325,"en_abstract_reference_PubMed_n":325,
                 "flow":{"extract":1462,"intersection_of_eligibility":910,"complete_analysis":347},
                 "dropped_between_eligible_and_complete":910-347,
                 "dropped_between_eligible_and_complete_pct":100*(910-347)/910,
                 "table1":{"total":347,"survival":318,"all_deaths":D,
                           "size_no_known_measurement_alive_and_dead":tab1_unknown,
                           "size_no_known_measurement_total":sum(tab1_unknown)},
                 "method_unknown_tumor_size_count":40,
                 "figure4A_literal":"Training Set AUC=0.824 (n=347, Test)",
                 "figure4A_auc":"0.824",
                 "p_mapping":{
                    "age_22_to_40_vs_over_40":{"discussion_multivariable":"0.019","table2_univariate":"0.019","table3_multivariable":"0.034"},
                    "tumor_size_at_least_15_vs_below_15":{"discussion_multivariable":"0.037","table2_univariate":"0.037","table3_multivariable":"0.043"},
                    "surgery_yes_vs_no_positive_control":{"discussion_multivariable":"0.001","table2_univariate":"0.022","table3_multivariable":"0.001"},
                 }},
        "KM_point_bound":event_bounds(),"CI":ci_results(),
        "qi":{"all_n":qitrain+qival,"training_n":qitrain,"validation_n":qival,"printed_training_to_validation":"7:3",
              "observed_training_pct":100*qitrain/(qitrain+qival),"observed_validation_pct":100*qival/(qitrain+qival),
              "train_C_index":"0.714","train_C_index_abstract_CI":["0.695","0.743"],
              "train_C_index_results_CI":["0.695","0.733"],
              "validation_C_index_and_matching_CI":["0.756","0.735","0.787"]},
    }
    return out

if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,sort_keys=True,indent=2))
