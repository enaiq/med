#!/usr/bin/env python3
"""Offline calculations on published group totals and aggregate graph calibration."""
import json
from math import comb, erfc, exp, log, prod, sqrt
from pathlib import Path
from statistics import NormalDist

root=Path(__file__).resolve().parent
v=json.loads((root/"source-values.json").read_text(encoding="utf-8"))["as_printed"]
ct=v["counts"]
assert sum(ct["safety_and_itt"])==ct["randomized"]
assert ct["screened"]-ct["randomized"]==14
assert sum(ct["control_treatment_counts"])==ct["safety_and_itt"][1]
assert [sum(a) for a in zip(*ct["diameter"].values())]==ct["fas"]

f=v["figure3A_aggregate"]
p=[(f["y_survival_zero"]-x)/(f["y_survival_zero"]-f["y_survival_one"]) for x in f["red_four_km_steps_y_levels"]]
theoretical=[1,7/8,6/8,9/16,0]
assert max(abs(a-b) for a,b in zip(p,theoretical))<0.00004
assert f["y_previous_red_plateau"]==f["red_four_km_steps_y_levels"][-2]
median=v["efficacy"]["small_os"]["median"][0]
assert f["last_red_down_read_in_published_30_to_33_month_bin"] and 30<median<33
late_at_risk = f["red_risk_month_0_3_6_9_12_15_18_21_24_27_30_33"][-2]-f["red_censor_marks_between_month30_and_reported_median"]
assert late_at_risk==1 and 30<median<33
assert f["red_all_censor_indicators"]+v["efficacy"]["small_os"]["deaths"][0]==ct["diameter"]["small"][0]
assert f["blue_steps"]+f["blue_censor_indicators"]==ct["diameter"]["small"][1]
assert f["blue_steps"]==v["efficacy"]["small_os"]["deaths"][1]
assert sum(ct["diameter"]["small"])+sum(ct["diameter"]["large"])==74

def risk_100(k,n): return round(100*k/n,6)
def fisher_2s(k1,n1,k2,n2):
    K=k1+k2
    def w(k):
        return comb(n1,k)*comb(n2,K-k)
    return sum(w(k) for k in range(max(K-n2,0),min(n1,K)+1) if w(k)<=w(k1))/comb(n1+n2,K)
orr=fisher_2s(ct["orr_responses"][0],ct["fas"][0],ct["orr_responses"][1],ct["fas"][1])
assert round(orr,3)==.361
out_safety={}
for name,rr in v["safety_asco_slide13_and_article_table2"].items():
    n=ct["safety_and_itt"]
    out_safety[name]={"slide_pct":[risk_100(x,y) for x,y in zip(rr["slide"],n)],"article_pct":[risk_100(x,y) for x,y in zip(rr["article"],n)],"slide_minus_formal_count":[a-b for a,b in zip(rr["slide"],rr["article"])],"slide_minus_formal_percentage_point":[risk_100(a-b,z) for a,b,z in zip(rr["slide"],rr["article"],n)]}
sg=v["article_supplement_highest_grade_all_cause"]
assert [sum(a) for a in sg]==v["safety_asco_slide13_and_article_table2"]["grade_ge3_all_cause"]["article"]
assert [a[-1] for a in sg]==v["safety_asco_slide13_and_article_table2"]["leading_to_death_all_cause"]["article"]
fl=v["flow_discontinuation"]
assert sum(fl["asco_slide_active_labels"])==sum(fl["article_active_labels"])==fl["counts"][0]
assert fl["article_active_labels"][1]-fl["article_adverse_with_concurrent_progression"]==v["safety_asco_slide13_and_article_table2"]["permanent_discontinuation_all_cause"]["article"][0]
assert all(r["slide"]==r["article"] for k,r in v["safety_asco_slide13_and_article_table2"].items() if k.endswith("_treatment_related"))

def fit_interval(ci,level):
    lo,hi=ci
    z=NormalDist().inv_cdf((1+level)/2)
    return log(lo*hi)/2,log(hi/lo)/(2*z)

def implied_se_bounds(ci,level,round_half_width=.005):
    lo,hi=ci
    z=NormalDist().inv_cdf((1+level)/2)
    d=round_half_width
    return [log((hi-d)/(lo+d))/(2*z),log((hi+d)/(lo-d))/(2*z)]

def rounded_logwald_p_range(hr,ci,level,round_half_width=.005):
    low_se,high_se=implied_se_bounds(ci,level,round_half_width)
    a,b=sorted((abs(log(hr-round_half_width)),abs(log(hr+round_half_width))))
    return [erfc(b/(sqrt(2)*low_se)),erfc(a/(sqrt(2)*high_se))]

def analysis_row(e):
    mid,se=fit_interval(e["ci"],.95)
    p=lambda h:erfc(abs(h)/(sqrt(2)*se))
    return {"center":exp(mid),"standard_error":se,"wald_p_at_ci_center":p(mid),"wald_p_at_public_hr":p(log(e["hr"])),"wald_p_possibility_bounds_by_independent_rounding":rounded_logwald_p_range(e["hr"],e["ci"],.95)}
out_efficacy={name:analysis_row(e) for name,e in v["efficacy"].items()}
e=v["efficacy"]["fas_os"]
mid,se=fit_interval(e["ci"],e["article_ci_level"])
z90=NormalDist().inv_cdf(.95)
recomputed_90=[exp(mid-z90*se),exp(mid+z90*se)]
bounds_90=implied_se_bounds(e["ci"],.90)
bounds_95=implied_se_bounds(e["ci"],.95)
assert bounds_90[0]>bounds_95[1]
for k in ("fas_os","fas_pfs","itt_os"):
    a=out_efficacy[k]["wald_p_possibility_bounds_by_independent_rounding"]
    assert a[0]<v["efficacy"][k]["asco_p"]<a[1]
mid_small,se_small=fit_interval(v["efficacy"]["small_os"]["ci"],.95)
mid_large,se_large=fit_interval(v["efficacy"]["large_os"]["ci"],.95)
z_int=(log(v["efficacy"]["small_os"]["hr"])-log(v["efficacy"]["large_os"]["hr"]))/sqrt(se_small**2+se_large**2)
approx_interaction=erfc(abs(z_int)/sqrt(2))
assert approx_interaction>.25
e0=v["efficacy"]["fas_os"]
assert v["document_identity"]["nhsa_os_fingerprint"]==e0["asco_median"]+[e0["hr"],e0["asco_p"],e0["asco_and_company_6mo"][0],e0["asco_and_company_12mo"][0],e0["asco_and_company_6mo"][1],e0["asco_and_company_12mo"][1]]
cl=v["endpoint_clocks"]
assert cl["protocol_os"]!=cl["published_os"]==cl["nct_os"]
assert cl["nct_pfs"]!=cl["published_pfs"]==cl["published_os"]
assert cl["protocol_list_of_cycles"]==cl["protocol_secondary_list_labeled_weeks"]
assert [4*i for i in cl["protocol_list_of_cycles"]]==cl["publication_list_of_weeks"]

out={
"randomized_and_fas":{"randomized":ct["randomized"],"fas":sum(ct["fas"]),"excluded_by_arm":[a-b for a,b in zip(ct["safety_and_itt"],ct["fas"])],"diameter_observed":74,"diameter_missing":sum(ct["diameter"]["missing"]),"fisher_orr_two_sided":orr},
"small_subgroup_public_km":{"published_median_month":median,"censor_marks_between_month_30_and_median":f["red_censor_marks_between_month30_and_reported_median"],"axis_derived_survival_levels":p,"survival_levels_for_exact_eight_starting_observations":theoretical,"at_risk_month_30":2,"late_risk_implied_by_mark":late_at_risk,"absolute_median_contrast_months":32.5-4.2,"small_to_large_HR_point_ratio":.27/.58,"independent_subgroup_log_wald_interaction_approximation_p":approx_interaction},
"insurance_single_trial_fingerprint_fields_matched":8,
"safety_recalculations":out_safety,
"survival_interval_checks":{"unrounded_from_95_ci_approx_90_ci":recomputed_90,"implied_se_positive_95_rounded_bounds":bounds_95,"implied_se_90_rounded_bounds":bounds_90,"rows":out_efficacy},
"validations":{"six_trial_counts_and_diameter_rows_close":True,"formal_supplement_grade_top_rows_close":True,"three_period_one_sources_and_ITT_FAS_are_distinct":True,"both_OS_and_PFS_have_origin_definition_comparisons":True,"registered_and_quoted_identifier_distinct":v["document_identity"]["secondary_review_printed_id"]!=v["document_identity"]["fugen"][1][1]}
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
