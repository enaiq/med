#!/usr/bin/env python3
"""Offline consistency checks using only the accompanying published aggregates."""
import itertools
import json
import math
import statistics
from fractions import Fraction as F
from pathlib import Path

data=json.loads((Path(__file__).resolve().parent/"inputs.json").read_text(encoding="utf-8"))


def interval(a):
    v=F(a)
    m=F(1,2*10**len(a.partition(".")[2]))
    return v-m,v+m


def pct(k,n):
    return 100*F(k,n)


def round_compatible(k,n,printed):
    low,high=interval(printed)
    return low <= pct(k,n) <= high


def effects(b_s,l_s,u_s,p_s):
    """Enclose ordinary symmetric normal-Wald P over all printed rounding cells."""
    b,L,U=map(F,(b_s,l_s,u_s))
    b1,b2=interval(b_s)
    L1,L2=interval(l_s)
    U1,U2=interval(u_s)
    assert U1>L2
    constraints=[(1,0,b2),(-1,0,-b1),(1,-1,L2),(-1,1,-L1),
                 (1,1,U2),(-1,-1,-U1)]
    vertices=set()
    for (a,c,d),(e,f,g) in itertools.combinations(constraints,2):
        det = a*f-e*c
        if det:
            p,q=(d*f-g*c)/det,(a*g-e*d)/det
            if all(a*p+c*q <= d for a,c,d in constraints):
                assert q > 0
                vertices.add((p,q))
    p1,p2=(F(0),F(p_s[1:])) if p_s.startswith("<") else interval(p_s)
    p1=max(F(0),p1)
    zcrit=statistics.NormalDist().inv_cdf(.975)
    sign_ci=(L1>0 or U2<0)
    crosses_zero_certainly=(L2<0 and U1>0)
    r={"reported_b":b_s,"reported_ci":[l_s,u_s],"reported_p":p_s,
       "ci_midpoint":round(float((L+U)/2),8),
       "symmetric_rounding_feasible":bool(vertices),
       "duality_compatible_at_005":not((sign_ci and p1>F(1,20)) or (crosses_zero_certainly and p2<F(1,20)))}
    if vertices:
        ratios=[abs(i)/j for i,j in vertices]
        if min(i for i,j in vertices) <= 0 <= max(i for i,j in vertices):
            ratios.append(F(0))
        lo=math.erfc(float(max(ratios))*zcrit/math.sqrt(2))
        hi=math.erfc(float(min(ratios))*zcrit/math.sqrt(2))
        r.update({"normal_wald_rounded_range":[round(lo,10),round(hi,10)],
                  "normal_wald_compatible":lo <= float(p2) and float(p1) <= hi})
    else:
        r.update({"normal_wald_rounded_range":None,"normal_wald_compatible":False})
    return r


m=data["main_trial"]
main={month:{endpoint:effects(*x) for endpoint,x in e.items()}
      for month,e in m["table2_treatment_effects"].items()}
distances={month:{
    "symmetric_failures":[name for name,r in rows.items() if not r["symmetric_rounding_feasible"]],
    "duality_failures":[name for name,r in rows.items() if not r["duality_compatible_at_005"]],
    "normal_wald_failures":[name for name,r in rows.items() if not r["normal_wald_compatible"]]
} for month,rows in main.items()}
assert distances["12"]["duality_failures"]==["Caregiver self-efficacy"]
assert distances["12"]["symmetric_failures"]==["QoL-AD","Caregiver self-efficacy","Zarit-12"]
assert main["6"]["PHQ-9"]["normal_wald_rounded_range"][0]>.001
assert m["body_qol12_ci_order"]==m["abstract_qol12_ordered_ci"][::-1]
assert F(m["body_qol12_ci_order"][0]) > F(m["body_qol12_ci_order"][1])

ext=data["extension"]
arms=ext["active_flow"]
assert arms["care_ecosystem"][0]+arms["usual_care"][0] == ext["analysis_total"]
assert arms["care_ecosystem"][-1]+arms["usual_care"][-1] == 112
retention={}
for arm in ("care_ecosystem","usual_care"):
    baseline=arms[arm][0];n=arms[arm][-1]
    p=ext["printed_active_retention_pct"][arm]
    retention[arm]={"count":n,"baseline":baseline,
                    "computed_pct":round(float(pct(n,baseline)),8),
                    "printed_pct":p,"compatible":round_compatible(n,baseline,p),
                    "candidate_integer_denominators_at_printed_pct":[d for d in range(n,baseline+1) if round_compatible(n,d,p)]}
assert retention["care_ecosystem"]["compatible"] and not retention["usual_care"]["compatible"]

survey=ext["solicited_last_survey"]
survey_cases={}
for name,n,p in ext["printed_survey"]:
    low,high=interval(p)
    assert low>0
    max_possible_int_denominator=math.floor(F(100*n,1)/low)
    survey_cases[name]={"count":n,"solicited":survey,
                        "computed_pct":round(float(pct(n,survey)),8),
                        "printed_pct":p,"compatible":round_compatible(n,survey,p),
                        "candidate_integer_denominators_any_size":[d for d in range(n,max_possible_int_denominator+1) if round_compatible(n,d,p)]}
assert survey_cases["all_years_helpful"]["candidate_integer_denominators_any_size"]==[]
assert survey_cases["first_year_most_helpful"]["compatible"]
assert survey_cases["not_helpful"]["compatible"]

main_original=m["n_care_ecosystem"]+m["n_usual_care"]
assert main_original+ext["original_trial_further_cohort"]==ext["extended_sampling_base"]
assert len(arms["period_years"])==6 and all(0<=n<=ext["analysis_total"] for n in arms["care_ecosystem"]+arms["usual_care"])
nnt_1=F(m["n_care_ecosystem"],m["model_based_count_of_avoided_ed_visits"])
nnt_2=F(m["n_care_ecosystem"],m["model_based_count_of_avoided_depression_cases"])
assert math.ceil(nnt_1)==m["reported_NNT_ED"] and math.ceil(nnt_2)==m["reported_NNT_depression"]
cost=data["claims"]
amortized=F(cost["first_six_savings"]+cost["second_six_savings"],12)
assert round(float(amortized))==cost["printed_reduction_monthly"]

def boxes_overlap(a,b):
    al,ah=interval(a);bl,bh=interval(b)
    return max(al,bl)<=min(ah,bh)


def compare_registered():
    reg=data["current_registry_results"]
    registry_n=sum(reg["models"]["QoL-AD"]["analysis_n"])
    assert reg["qol_reported_complete_baseline_and_12mo"] and registry_n==765
    assert registry_n > m["survey_at_12mo"]+ext["original_trial_further_cohort"]
    out={}
    for name, info in reg["models"].items():
        trial=m["table2_treatment_effects"]["12"][name]
        a=info["effect"]
        out[name]={"publication_b_ci_p":trial,"registered_b_ci_p":a,
                   "each_printing_interval_overlaps":[boxes_overlap(t,r) for t,r in zip(trial,a)],
                   "registered_analysis_n":info["analysis_n"]}
    assert out["Zarit-12"]["each_printing_interval_overlaps"]==[True,True,True,False]
    assert out["Caregiver self-efficacy"]["each_printing_interval_overlaps"]==[True,False,True,True]
    assert out["QoL-AD"]["each_printing_interval_overlaps"]==[False,False,False,True]
    assert interval(m["table2_treatment_effects"]["12"]["Zarit-12"][3])[1] < F("0.05")
    assert interval(reg["models"]["Zarit-12"]["effect"][3])[0] > F("0.05")
    return {"same_nominal_model_comparisons":out,
            "qol_posted_analysis_n_with_complete_label":registry_n,
            "published_surveys_at_12_months":m["survey_at_12mo"],
            "bound_even_adding_later_protocol_enrollees":m["survey_at_12mo"]+ext["original_trial_further_cohort"]}


def figure1():
    base=ext["extended_sampling_base"]
    original=m["n_usual_care"]
    printed=ext["figure1_original_allocation_printed"]
    blocked=ext["figure1_low_baseline_burden_excluded"]
    by_total=base-printed["care_ecosystem"]
    by_exclusion=ext["active_flow"]["usual_care"][0]+blocked["usual_care"]
    assert by_total==by_exclusion==277
    assert printed["usual_care"]+printed["care_ecosystem"]==754
    assert printed["usual_care"]-blocked["usual_care"]==109
    assert printed["care_ecosystem"]-blocked["care_ecosystem"]==ext["active_flow"]["care_ecosystem"][0]
    assert by_total-original==9 and printed["care_ecosystem"]-m["n_care_ecosystem"]==15
    return {"published_parent_label":base,
            "sum_of_printed_allocated_arms":sum(printed.values()),
            "control_allocated_printed":printed["usual_care"],
            "control_allocated_implied_by_parent_total":by_total,
            "control_allocated_implied_by_exclusion_and_child_total":by_exclusion,
            "control_after_exclusion_from_printed_allocation":printed["usual_care"]-blocked["usual_care"],
            "control_after_exclusion_as_printed":ext["active_flow"]["usual_care"][0],
            "fresh_enrollees_implied_by_closed_parent_arms":[15,9]}


def nearby_distinct_pair():
    b=data["china"]["hotline_section"]
    out={}
    for name,i,w,j,v,p in b["tremont"]["table2"]:
        change=F(i)-F(w)-(F(j)-F(v))
        assert change==F(p)
        out[name]=float(change)
    return {"one_week_pooled_change_from_baseline":b["hodgson"]["net_vs_baseline_one_week"],
            "six_month_between_arm_net_percentage_points":out}

print(json.dumps({
    "mother_table2_by_month":main,
    "mother_table2_compatibility_summary":distances,
    "registered_results_vs_mother":compare_registered(),
    "domestic_27_29_distinct_parent_sources":nearby_distinct_pair(),
    "self_efficacy_missing_minus_sign_sensitivity_only":effects("0.64","-0.14","1.41",".11"),
    "extension_figure_1_parent_child_counts":figure1(),
    "extension_five_year_active_retention":retention,
    "extension_terminal_survey":survey_cases,
    "positive_controls":{"12_month_original_protocol":main_original,
     "same_protocol_with_additional_enrollment":ext["extended_sampling_base"],
     "high_baseline_burden_extension":ext["analysis_total"],
     "high_burden_enrichment_arm_increase_from_original":[arms["care_ecosystem"][0]-m["baseline_high_zarit_12_at_least_17"][0],arms["usual_care"][0]-m["baseline_high_zarit_12_at_least_17"][1]],
     "nnt_estimated_ED_quotient":round(float(nnt_1),8),
     "nnt_estimated_depression_quotient":round(float(nnt_2),8),
     "claims_amortized_monthly_savings":round(float(amortized),8)}
},indent=2,ensure_ascii=False))
