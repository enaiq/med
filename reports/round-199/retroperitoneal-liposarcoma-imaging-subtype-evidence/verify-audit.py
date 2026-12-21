#!/usr/bin/env python3
"""Reproduce the aggregate retroperitoneal liposarcoma audit, stdlib only."""
from fractions import Fraction
import json
from math import comb, erfc, exp, pi, sqrt
from pathlib import Path


def nearest_matches(actual, text):
    """Allow both half-ties; rates in percentage units, not fractions."""
    places = len(text.partition(".")[2])
    return abs(actual - Fraction(text)) <= Fraction(1, 2 * 10 ** places)


def rate_matches(text, maximum):
    return [
        [x, n] for n in range(1, maximum + 1) for x in range(n + 1)
        if nearest_matches(100 * Fraction(x, n), text)
    ]


def dec(x):
    return round(float(x), 10)


def margin_bounds(pathology_counts, error_count):
    """DP over per-origin number of errors; each destination has free margin."""
    low = {0: 0}
    high = {0: 0}
    n_bins = len(pathology_counts)
    for i, p_i in enumerate(pathology_counts):
        possible_moves = [pathology_counts[j] - p_i for j in range(n_bins) if j != i]
        low_next, high_next = {}, {}
        for old in low:
            for e in range(min(p_i, error_count-old)+1):
                k = old + e
                a = low[old] + e * min(possible_moves)
                b = high[old] + e * max(possible_moves)
                low_next[k] = min(a, low_next.get(k, a))
                high_next[k] = max(b, high_next.get(k, b))
        low, high = low_next, high_next
    perfect_dot = sum(p_i ** 2 for p_i in pathology_counts)
    return perfect_dot, [perfect_dot + low[error_count], perfect_dot + high[error_count]]


def feng(f):
    n = f["cohort_total"]
    q = f["sentence_count_role_not_fixed"]
    totals = [r["n"] for r in f["pathology_groups"]]
    candidates = rate_matches(f["accuracy_pct"], n)
    within_q = [r for r in candidates if r[1] == q]
    assert sum(totals) == n
    assert candidates == [[77,85]] and not within_q
    errors = n - q
    base, (min_dot,max_dot) = margin_bounds(totals, errors)
    k_low = Fraction(q*n-max_dot, n*n-max_dot)
    k_high = Fraction(q*n-min_dot, n*n-min_dot)
    assert (base, min_dot, max_dot) == (2739,2371,3065)
    assert k_low == Fraction(87,104) and k_high == Fraction(2087,2427)
    assert k_low > Fraction(f["reported_kappa"]) + Fraction(1,200)
    x = float(f["reported_comparison"]["chi_square"])
    asymptotic = [erfc(sqrt(x/2)), exp(-x/2),
                  erfc(sqrt(x/2)) + sqrt(2*x/pi)*exp(-x/2),
                  exp(-x/2)*(1+x/2)]
    return {
        "accuracy_fraction_candidates_up_to_reported_n": candidates,
        "accuracy_fraction_candidates_at_n_77": within_q,
        "conditional_kappa_if_77_correct_on_all_85": {
            "errors":errors,
            "pathology_prediction_margin_dot_if_perfect":base,
            "feasible_margin_dot_min_max":[min_dot,max_dot],
            "chance_agreement_pct_min_max":[dec(100*Fraction(min_dot,n*n)),dec(100*Fraction(max_dot,n*n))],
            "unweighted_kappa_min_max":[dec(k_low),dec(k_high)],
            "unweighted_kappa_exact_min_max":[str(k_low),str(k_high)],
            "published_kappa":f["reported_kappa"],
            "unrounded_kappa_upper_bound_for_print_as_0_83_with_nearest_rounding":0.835,
            "unrounded_kappa_intersects_truncation_bin_0_83_to_0_84":k_low < Fraction("0.84"),
        },
        "asymptotic_chi_square_p_given_point_2_33_by_df_as_role_check": {
            str(j+1):dec(v) for j,v in enumerate(asymptotic)
        }
    }


def exact_mcnemar(b,c):
    t = b+c
    return min(Fraction(1), Fraction(2*sum(comb(t,k) for k in range(min(b,c)+1)),2**t))


def li(l):
    n=l["cohort_total"]
    ct=rate_matches(l["ct_accuracy_pct"],n)
    mri=rate_matches(l["mri_accuracy_pct"],n)
    assert sum(x["n"] for x in l["pathology_groups"]) == n
    assert ct == [[23,33]] and mri == [[11,15],[22,30]]
    scenarios = []
    total_ct_success=ct[0][0]
    for mr_correct, shared_n in mri:
        low_ct=max(0,total_ct_success-(n-shared_n))
        high_ct=min(shared_n,total_ct_success)
        p_values=[]
        for ct_correct in range(low_ct,high_ct+1):
            for both in range(max(0,ct_correct+mr_correct-shared_n), min(ct_correct,mr_correct)+1):
                p_values.append(exact_mcnemar(ct_correct-both,mr_correct-both))
        scenarios.append({
           "assumed_mri_subset_of_full_ct_cohort_n":shared_n,
           "mri_correct":mr_correct,
           "compatible_ct_correct_in_subset_min_max":[low_ct,high_ct],
           "compatible_exact_two_sided_mcnemar_p_min_max":[dec(min(p_values)),dec(max(p_values))],
        })
    return {
        "ct_accuracy_candidates_up_to_n33":ct,
        "mri_accuracy_candidates_up_to_n33":mri,
        "mri_accuracy_candidates_at_n33":[x for x in mri if x[1]==n],
        "paired_subsets_illustrative_only":scenarios,
        "disease_terms_on_accuracy_sentence":[l["result_term_on_chinese_accuracy_sentence"],l["result_term_on_english_accuracy_sentence"]]
    }


def main():
    data=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    print(json.dumps({"feng_2018":feng(data["feng_2018"]),"li_2019":li(data["li_2019"])},
                     ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
