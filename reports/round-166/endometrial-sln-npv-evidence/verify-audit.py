#!/usr/bin/env python3
"""Offline audit of diagnostic published margins; input contains no subject rows."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys


def val(x):
    return round(float(x), 12)


def pct(k, n):
    return val(100 * F(k,n)) if n else None


def in_print(p, printed, digits):
    y = F(printed)
    half_unit = F(1,2*10**digits)
    return y-half_unit <= p < y+half_unit


def npv(a):
    n, pos, tp, fn = [a[k] for k in ("n","reference_positive","tp","fn")]
    printed_tn, printed_test_negative = a["printed_npv_fraction"]
    reference_neg = n-pos
    assert tp+fn==pos and printed_test_negative-printed_tn==fn
    unique_counts = [(tn,tn+fn) for tn in range(reference_neg+1)]
    assert fn>0
    exact_rounding_ok = [(tn,j) for (tn,j) in unique_counts if
                         in_print(100*F(tn,j),a["printed_npv_percent"],1)]
    assert (printed_tn,printed_test_negative) not in unique_counts
    assert not exact_rounding_ok
    max_npv = pct(reference_neg,reference_neg+fn)
    return {
        "sensitivity_pct":pct(tp,pos),
        "fnr_pct":pct(fn,pos),
        "max_TN_and_NPV_denominator":[reference_neg,reference_neg+fn],
        "max_npv_pct":max_npv,
        "fraction_as_printed_percent":pct(printed_tn,printed_test_negative),
        "printed_NPV_minus_max_pp":val(100*(F(printed_tn,printed_test_negative)-F(reference_neg,reference_neg+fn))),
        "gap_in_printed_TN_and_test_negative_n_above_max":[printed_tn-reference_neg,printed_test_negative-(reference_neg+fn)],
        "minimum_total_n_if_printed_fraction_and_tp_hold":printed_test_negative+tp,
        "whole_group_one_minus_FN_over_n_pct":pct(n-fn,n),
        "largest_correct_fraction_if_zero_FP_pct":pct(tp+reference_neg,n),
        "one_decimal_printed_NPV_fit_count":len(exact_rounding_ok)
    }


def side_group(c):
    st, bi, n = c["any_side"],c["bilateral"],c["total"]
    side = st+bi
    if "left_only" in c:
        assert c["left_only"]+c["right_only"]+bi==st
    return {"detected_any_side_pct":pct(st,n),"detected_bilateral_pct":pct(bi,n),
            "one_side_n":st-bi,"unmapped_n":n-st,
            "mapped_hemipelves_and_all_opportunities":[side,2*n],"mapped_hemipelves_pct":pct(side,2*n)}


def wang_tian(t):
    a=t["aggregate_groups"]["has_mapped_sln"]
    b=t["aggregate_groups"]["guideline_algorithm_all"]
    c=side_group(t["coverage"])
    assert a["n"]==t["coverage"]["any_side"] and b["n"]==t["coverage"]["total"]
    v={"restricted":npv(a),"all":npv(b),"coverage":c}
    v["conditional_same_reference_and_nested_set"]={
        "additional_patient_count":b["n"]-a["n"],
        "additional_reference_positive_count":b["reference_positive"]-a["reference_positive"],
        "change_in_number_detected_reference_positive":b["tp"]-a["tp"],
        "change_in_FN_count":b["fn"]-a["fn"]
    }
    return v


def wang_yating(t):
    a=t["all_full_reference"]
    c=t["coverage"]
    assert a["n"]==c["total"]
    k=c["any_side"]-a["tp"]
    return {"full_group_if_published_patient_margins_apply":npv(a),"coverage":side_group(c),
            "printed_NPV_numer_matches_any_mapping_count":a["printed_npv_fraction"][0]==c["any_side"],
            "maximum_test_negative_count_if_only_mapped_with_same_tp":k,
            "mapped_layer_if_FN_is_included_TN_max_and_NPV_max":[k-a["fn"],pct(k-a["fn"],k)]}


def chen(a):
    k,n = a["published_fraction_for_identification_wording"]
    assert n==a["n_analyzed"]
    return {"published_28_of_29_pct":pct(k,n),"both_sides_pct":pct(a["n_bilateral"],a["n_mapped"]),
            "if_all_n_reference_positive_and_zero_FN_post_then_test_negative_count":0,
            "under_that_literal_common_denominator_post_NPV":None}


def shrec(x):
    k,n,missed,u=(x[j] for j in ("narrow_pelvic_detected","pelvic_reference_positive",
                              "nodal_positive_narrow_false_negative","nodal_positive_narrow_unmapped"))
    assert k+missed+u==n
    return {
        "narrow_coverage_among_all_pelvic_reference_positives":[k,n,pct(k,n)],
        "conditional_exclude_just_unmapped":[k,n-u,pct(k,n-u)],
        "conditional_point_rounds_to_printed_value":in_print(100*F(k,n-u),x["narrow_sensitivity_printed_percent"],0),
        "two_additions_for_combined_positive_coverage":[k+missed+u,n,pct(k+missed+u,n)]
    }


def main():
    loc=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("aggregate-inputs.json")
    d=json.load(sys.stdin) if loc=="-" else json.loads(Path(loc).read_text(encoding="utf-8"))
    out={
        "local_wang_tian_2020":wang_tian(d["local_2020_wang_tian"]),
        "local_wang_yating_2020":wang_yating(d["local_2020_wang_yating"]),
        "local_chen_2020_literal_text_check":chen(d["local_2020_chen"]),
        "shrec_2019_scope":shrec(d["shrec_2019_public_abstract"])
    }
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
