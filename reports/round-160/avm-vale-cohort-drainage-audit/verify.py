#!/usr/bin/env python3
"""Offline reconstruction of public AVM aggregate results; standard library only."""
from decimal import Decimal as D
from itertools import product
from fractions import Fraction
from math import comb, erfc, exp, log, sqrt
from statistics import NormalDist
import json

NORMAL = NormalDist()
Z95 = NORMAL.inv_cdf(.975)
JAMA_N = {"derivation": 3585, "external": 377, "survival": 1028}
JAMA_EVENTS = {"derivation_at_presentation": (2189,3585),
               "external_at_presentation": (225,377), "survival_observed": (36,1028)}
JAMA_SUBGROUPS = {"retrospective": (793,1028), "prospective": (235,1028)}
JAMA_VALE = {"derivation":"0.77", "external":"0.85", "survival":"0.73"}
JAMA_R2ED = {"derivation":"0.72", "external":"0.66", "survival":"0.58"}
REVIEW_R2ED = {"external":"0.72","survival":"0.66"}
# Labelling examples: use three other VALE components and flip the E predicate.
VALE_OTHER_WEIGHTS = (2,-4,1)
AJNR_N = (77,103)
AJNR_ROWS = {"deep_venous_drainage": (17,38,".035"),
             "single_vein": (33,65,".07"), "stenosis": (11,27,".07"),
             "diffuse_nidus": (15,38,".01"), "flow_related_aneurysm": (14,43,".001")}
AJNR_CI = {"deep_architecture": (2.315,1.018,6.947), "diffuse_architecture":(2.863,1.180,6.947),
           "single_artery_combined": (1.112,.768,1.608)}
HE_CI = {"single_venous": (4.78,2.52,9.40), "deep_venous": (3.46,1.90,6.28),
         "aneurysm_like": (4.33,2.24,8.38)}
HE_CHI2 = (24.70,14.29,17.37,27.80)


def risk(n):
    return "low" if n < -2 else "high" if n > 1 else "moderate"


def percent(x):
    return float(100 * Fraction(*x))


def two_sided_z(z):
    return erfc(abs(z)/sqrt(2))


def tests(a,c,nm,nn):
    b,d = nm-a, nn-c
    N,K = nm+nn, a+c
    cross = abs(a*d - b*c)
    div = nm * nn * K * (N-K)
    x2 = N * cross**2 / div
    x2y = N * max(0,cross-N/2)**2 / div
    w = lambda k: comb(nm,k) * comb(nn,K-k)
    W = sum(w(k) for k in range(max(0,K-nn),min(nm,K)+1) if w(k) <= w(a))
    return {"pearson":erfc(sqrt(x2/2)),"yates":erfc(sqrt(x2y/2)),
            "fisher_probability_ordering": float(Fraction(W,comb(N,K)))}


def logistic_print(o,lo,hi,display_decimal):
    tick = .5 * 10**(-display_decimal)
    se0 = log(hi/lo)/(2*Z95)
    return {"center":sqrt(lo*hi), "point_print_range":[o-tick,o+tick],
            "ci_log_center_range":[sqrt((lo-tick)*(hi-tick)),sqrt((lo+tick)*(hi+tick))],
            "implied_upper_if_point_and_lower_kept":o*o/lo,
            "log_se":se0,"log_se_upper_under_rounding":log((hi+tick)/(lo-tick))/(2*Z95),
            "log_wald_p_using_printed_point_and_width":two_sided_z(log(o)/se0)}


def main():
    value_match = {}
    for cohort in REVIEW_R2ED:
        value_match[cohort] = {
            "comparison_value_in_review": REVIEW_R2ED[cohort],
            "original_cohort_at_that_display_value": next(
                    k for k,x in JAMA_R2ED.items() if x == REVIEW_R2ED[cohort]),
            "same_cohort_original_r2ed": JAMA_R2ED[cohort],
            "review_visible_gap":str(D(JAMA_VALE[cohort])-D(REVIEW_R2ED[cohort])),
            "same_cohort_gap":str(D(JAMA_VALE[cohort])-D(JAMA_R2ED[cohort]))}
    assert value_match["external"]["original_cohort_at_that_display_value"] == "derivation"
    assert value_match["survival"]["original_cohort_at_that_display_value"] == "external"
    assert JAMA_N["derivation"]+JAMA_N["external"] == 3962
    assert sum(x[0] for x in JAMA_SUBGROUPS.values())==JAMA_N["survival"]
    assert round(percent(JAMA_EVENTS["survival_observed"]),1)==3.5
    assert round(percent(JAMA_SUBGROUPS["prospective"]),1)==22.9
    assert round(percent(JAMA_SUBGROUPS["retrospective"]),1)==77.1
    score = []
    for b in product((0,1),repeat=3):
        s = sum(w*x for w,x in zip(VALE_OTHER_WEIGHTS,b))
        score.append({"V_A_L":b,"E_present":[s+2,risk(s+2)],"E_absent":[s,risk(s)],
                      "stratum_changes":risk(s+2)!=risk(s)})
    assert sum(x["stratum_changes"] for x in score)==4
    assert sorted(set(y for x in score for y in (x["E_present"][0],x["E_absent"][0]))) == list(range(-4,6))
    controls = [{"raw_denom":n,"any":a,"exclusive":e,"mixed_if_nested":a-e} for n,a,e in
                ((3528,1415,850),(377,170,107),(1028,305,92))]
    rough_univ = {k:float(Fraction(e*(1396-c),(2189-e)*c)) for k,e,c in
                  (("V",1477,468),("L",693,200),("E_completed",721,137))}
    assert all(round(rough_univ[x],2)==y for x,y in (("V",4.11),("L",2.77),("E_completed",4.51)))
    li_tests={k:{"unruptured_ruptured_counts":[a,c],"printed_p":p,**tests(a,c,*AJNR_N)}
              for k,(a,c,p) in AJNR_ROWS.items()}
    assert round(li_tests["deep_venous_drainage"]["fisher_probability_ordering"],3)==.035
    assert round(li_tests["stenosis"]["fisher_probability_ordering"],2)==.07
    assert max(li_tests["single_vein"][x] for x in ("pearson","yates","fisher_probability_ordering")) < .011
    li_ci={k:logistic_print(*v,3) for k,v in AJNR_CI.items()}
    assert li_ci["deep_architecture"]["point_print_range"][1] < li_ci["deep_architecture"]["ci_log_center_range"][0]
    n0,n1=133,47
    info=n0*n1/(4*(n0+n1))
    se0=4/sqrt(n0+n1)
    se1=1/sqrt(info)
    assert li_ci["single_artery_combined"]["log_se_upper_under_rounding"] < se0 < se1
    h_ci={k:logistic_print(*v,2) for k,v in HE_CI.items()}
    z=2.75
    assert two_sided_z(z+.005)/2 > .001
    pts={
       "cohort_and_comparator": {
         "presenting_or_followup_counts_and_percent":{k:[*v,percent(v)] for k,v in JAMA_EVENTS.items()},
         "conservative_subgroup_counts_and_percent":{k:[*v,percent(v)] for k,v in JAMA_SUBGROUPS.items()},
         "conservative_prose_printed_percent":22.9,"conservative_reported_all_annual_percent":.84,
         "auroc_vale":JAMA_VALE,"auroc_r2ed":JAMA_R2ED,"auroc_r2ed_survival_caption":.579,
         "reported_gap_aligned_by_cohort":value_match,"refitted_r2ed_derivation":.73},
       "different_drainage_predicates":{"any_vs_exclusive_by_cohort":controls,
         "synthetic_both_drains_deep_compare_E_present_with_single_test_E_absent":score,
         "rough_derivation_or_positive_controls":rough_univ},
       "ajnr":{"group_n":AJNR_N,"table_2_tests":li_tests,"table_3_printed_interval_checks":li_ci,
         "single_feeder_binary_variance_bound":{"n1_n0":[n1,n0],"se_min_ignoring_margin":se0,
         "se_min_with_margins":se1,"information_upper_bound":info}},
       "he":{"group_n":[223,101],"univariate_age_Z_printed":z,"p_two_sided":two_sided_z(z),
         "p_one_sided":two_sided_z(z)/2,
         "two_sided_p_range_under_Z_rounding":[two_sided_z(z+.005),two_sided_z(z-.005)],
         "chi_square_1df_positive_controls":{str(x):erfc(sqrt(x/2)) for x in HE_CHI2},
         "conditional_wald_interval_checks":h_ci},
    }
    print(json.dumps(pts,ensure_ascii=False,sort_keys=True,indent=2))

if __name__ == "__main__":
    main()
