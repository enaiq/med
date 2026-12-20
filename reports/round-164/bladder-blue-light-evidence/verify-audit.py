#!/usr/bin/env python3
"""Recompute published PHOTODYNAMIC evidence from public aggregate text only."""
from decimal import Decimal
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sys


def v(x):
    return round(float(x), 12)


def as_ratio(x):
    return F(Decimal(x))


def tail(n, k, p):
    if k <= 0:
        return 1
    if k > n:
        return 0
    return sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n+1))


def inverse_monotone(fn, goal):
    """Bisection of increasing functions on [0,1]."""
    lo, hi = 0.0, 1.0
    for _ in range(90):
        mid = (lo+hi)/2
        if fn(mid) < goal:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def cp95(k,n):
    lo = inverse_monotone(lambda p: tail(n,k,p), 0.025) if k else 0.0
    hi = inverse_monotone(lambda p: tail(n,k+1,p), 0.975) if k < n else 1.0
    return [v(100*lo),v(100*hi)]


def one_line(k,n):
    return {"fraction":[k,n],"percent":v(100*F(k,n)),"clopper_pearson95_pct":cp95(k,n)}


def candidate_lesion_line(k, n):
    return {"fraction": [k, n], "percent": v(100*F(k,n)),
            "clopper_pearson95_pct_if_independent_lesions": cp95(k,n)}


def joint_lesions(rows, f):
    reconstructed={}
    for tag,union,bl,wl in rows:
        both = bl + wl - union
        assert 0 <= both <= min(bl,wl)
        reconstructed[tag]={"published_union":union,"both":both,
                            "blue_only":bl-both,"white_only":wl-both}
    btotal = sum(x[2] for x in rows)
    wtotal = sum(x[3] for x in rows)
    assert (f[0][1]-f[0][0],f[1][1]-f[1][0]) == (btotal,wtotal)
    return {"stages_under_union_definition":reconstructed,
            "pathology_confirmed_union":sum(x[1] for x in rows),"true_blue_white":[btotal,wtotal],
            "benign_detections_reproduced_among_flagged":{
                "blue":candidate_lesion_line(*f[0]),"white":candidate_lesion_line(*f[1])},
            "total_confirmed_blue_only_white_only":[
                sum(y[k] for y in reconstructed.values()) for k in ("blue_only","white_only")]}


def chapter_hu(h):
    n = h["paired_efficacy"]
    cc, add = h["paired_confirmed_nmibc"], h["paired_patients_additionally_detected"]
    q,g,o = h["cis_confirmed_persons"],h["cis_persons_with_new_lesion"],h["cis_persons_diagnosed_only_by_blue"]
    assert n + h["white_only"] == h["randomized"]
    assert h["enrolled"] - h["training_as_reported"] - h["randomized"] == 1
    p0 = as_ratio(h["one_proportion_design_threshold"])
    return {"abstract_vs_body_screening_gap": h["screened_in_standalone_results_prose"]-h["screened_in_abstract"],
            "before_enrollment_counts_implied_by_abstract_and_body":[h[k]-h["enrolled"] for k in (
                "screened_in_abstract","screened_in_standalone_results_prose")],
            "main_endpoint":one_line(add,cc),"main_exact_one_sided_against_0_10":float(tail(cc,add,p0)),
            "numerator_fixed_divided_by_all_paired_pct":v(100*F(add,n)),
            "confirmed_nmibc_paired_pct":v(100*F(cc,n)),
            "confirmed_nmibc_if_divided_by_all_randomized_pct":v(100*F(cc,h["randomized"])),
            "cis_three_patient_endpoints":{"confirmed_all_paired":one_line(q,n),
                "new_lesions_all_paired":one_line(g,n),"new_lesions_among_confirmed":one_line(g,q),
                "diagnosed_only_by_blue_among_confirmed":one_line(o,q)},
            "paired_lesion_tables_2_and_3":joint_lesions(h["frozen_rows"],h["table3_false_positive_among_modality_positive"]["paired_set"]),
            "per_protocol_lesion_tables_2_and_3":joint_lesions(h["per_protocol_rows"],h["table3_false_positive_among_modality_positive"]["per_protocol_set"])}


def chapter_meeting(c,h):
    a,n=c["rws_count"]
    assert c["main_count"]==[h["paired_patients_additionally_detected"],h["paired_confirmed_nmibc"]]
    p0=as_ratio(h["one_proportion_design_threshold"])
    tau=inverse_monotone(lambda p:tail(n,a,p),0.0001)
    # If claiming blue advantage for person-level detection, blue-only discordants
    # cannot outnumber patients with at least one additional blue-detected lesion.
    # For every compatible favourable discordant direction, enumerate the exact tail.
    pairs=[(x,y,tail(x+y,x,F(1,2))) for x in range(1,a+1) for y in range(0,x) if x+y<=n]
    pmin=min(item[2] for item in pairs)
    assert pmin==F(1,16)
    return {"rws_fraction":one_line(a,n),
            "rws_one_sided_p_applying_bridge_10_percent_null":v(tail(n,a,p0)),
            "rws_null_rate_yielding_one_sided_p_0_0001":v(tau),
            "paired_positive_direction_one_sided_exact_lower_bound":v(pmin),
            "paired_positive_direction_two_sided_exact_lower_bound":v(2*pmin),
            "published_cis_percent_from_stated_denominators":[v(100*F(*x)) for x in c["published_cis_sentence_counts"]]}


def chapter_photo(p):
    surv=[as_ratio(q) for q in p["three_year_recurrence_free_percent"]]
    diff=surv[0]-surv[1]
    bounds=[as_ratio(x) for x in p["nejm_abstract_ci_pp"]]
    mirror=[-bounds[1],-bounds[0]]
    a = as_ratio(p["nihr_scientific_summary_point_ci_pp"][0])
    b = as_ratio(p["nihr_clinical_results_point_ci_pp"][0])
    nihr_sum=list(map(as_ratio,p["nihr_scientific_summary_point_ci_pp"][1:]))
    nihr_res=list(map(as_ratio,p["nihr_clinical_results_point_ci_pp"][1:]))
    assert diff==as_ratio(p["nejm_abstract_rd_pp"]) and a==-diff and b==diff
    assert nihr_sum==nihr_res==mirror
    pr=[F(k,n) for k,n in zip(p["total_observed_recurrences"],p["analyzed_by_group"])]
    return {"three_year_rfs_pp_pdd_minus_wl":v(diff),
            "three_year_rfs_pp_wl_minus_pdd":v(-diff),
            "three_year_complement_of_rfs_pp_pdd_minus_wl":v(-diff),
            "rfs_ci_as_pdd_minus_wl":list(map(v,bounds)),
            "rfs_ci_as_wl_minus_pdd":list(map(v,mirror)),
            "observed_recurrence_crude_pct_not_km":[v(100*x) for x in pr],
            "crude_pdd_minus_wl_recurrence_pp":v(100*(pr[0]-pr[1])),
            "excluded_relative_to_randomized_arms":[x-y for x,y in zip(p["randomized_by_group"],p["analyzed_by_group"])]}


def chapter_cochrane(c):
    return {"hal_post_hoc_one_minus_hr_percent":{k:v(100*(1-as_ratio(x["hr"]))) for k,x in
            c["older_full_review_hal_post_hoc"].items()},
            "overall_one_minus_hr_percent":{k:v(100*(1-as_ratio(x))) for k,x in c["older_overall_hr"].items()}}


def main():
    loc=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("aggregate-inputs.json")
    d=json.load(sys.stdin) if loc=="-" else json.loads(Path(loc).read_text(encoding="utf-8"))
    h=d["china_bridge_hu"]
    o={"china_bridge_hu":chapter_hu(h),"meeting_li_2024":chapter_meeting(d["meeting_li_2024"],h),
       "photo":chapter_photo(d["photo"]),"cochrane_scope":chapter_cochrane(d["cochrane_scope"])}
    print(json.dumps(o,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
