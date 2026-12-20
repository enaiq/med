#!/usr/bin/env python3
"""Recompute published cohort-level evidence with the Python standard library."""
import itertools as it
import json
import sys
from decimal import Decimal
from fractions import Fraction as F
from math import comb, erfc, sqrt
from pathlib import Path


def decimal(s):
    return F(Decimal(s))


def rounds(x, target):
    """Nearest with half-up, for nonnegative fractions and printed strings."""
    q = F(1, 10 ** len(target.partition(".")[2]))
    lo = decimal(target) - q / 2
    return lo <= x < lo + q


def v(x):
    return round(float(x), 12)


def chi_fisher(q):
    """Independent, unweighted 2x2 tables; Fisher is probability ordered."""
    a, b, c, d = q
    n = a + b + c + d
    cross = (a + b) * (c + d) * (a + c) * (b + d)
    x = n * F((a * d - b * c) ** 2, cross)
    y = n * max(F(), abs(a * d - b * c) - F(n, 2)) ** 2 / cross
    def weight(k):
        return comb(a + b, k) * comb(c + d, a + c - k)
    p = sum(weight(k) for k in range(max(0, a - d),
                                     min(a + c, a + b) + 1) if weight(k) <= weight(a))
    return {"pearson_chisq": v(x), "pearson_p": v(erfc(sqrt(float(x) / 2))),
            "yates_p": v(erfc(sqrt(float(y) / 2))),
            "fisher_two_sided_p": v(F(p, comb(n, a + c)))}


def group_comparison(a, b):
    x, n = a
    y, m = b
    return {"group_1_percent": v(100 * F(x, n)), "group_2_percent": v(100 * F(y, m)),
            "difference_percentage_points": v(100 * (F(x, n) - F(y, m))),
            **chi_fisher((x, n - x, y, m - y))}


def marg(mat):
    return [list(map(sum, mat)), list(map(sum, zip(*mat)))]


def binary_auc(tp, fn, fp, tn):
    return (F(tp, tp + fn) + F(tn, fp + tn)) / 2


def ranked_auc(pos, neg, ranks):
    twice_wins = sum(a * b * (2 if ranks[i] > ranks[j] else int(ranks[i] == ranks[j]))
                     for i, a in enumerate(pos) for j, b in enumerate(neg))
    return F(twice_wins, 2 * sum(pos) * sum(neg))


def pattern_counts(n, echo, ct):
    for both in range(max(0, echo + ct - n), min(echo, ct) + 1):
        yield (n - echo - ct + both, ct - both, echo - both, both)


def zhao(z):
    n, m = z["pathology_cases"], z["pathology_controls"]
    raw = z["border_prose_rows_unclear_then_clear_columns_case_then_control"]
    group = [z["unclear_border"], z["clear_border"]]
    expected = [group, [n, m]]
    transpose = [list(col) for col in zip(*raw)]
    permuted = {x for x in it.permutations(sum(raw, [])) if marg([x[:2], x[2:]]) == expected}
    assert sum(group) == n + m == z["n"] and marg(transpose) == expected
    assert len(permuted) == 1 and marg(raw) == expected[::-1]
    echo = z["homogeneous_echo_by_pathology"]
    e_tp, e_fn, e_fp, e_tn = [echo[k] for k in ("tp", "fn", "fp", "tn")]
    assert e_tp + e_fn == n and e_fp + e_tn == m
    assert e_tp + e_fp == z["homogeneous_n"] and e_fn + e_tn == z["heterogeneous_n"]
    eauc = binary_auc(e_tp, e_fn, e_fp, e_tn)
    assert rounds(eauc, z["echo_auc_printed"])
    ct_pos = z["ct_positive_count"]
    fits = []
    for c_tp in range(max(0, ct_pos - m), min(n, ct_pos) + 1):
        c_fn, c_fp, c_tn = n - c_tp, ct_pos - c_tp, m - ct_pos + c_tp
        a = binary_auc(c_tp, c_fn, c_fp, c_tn)
        if rounds(a, z["ct_auc_printed"]):
            fits.append((c_tp, c_fn, c_fp, c_tn, a))
    assert len(fits) == 1
    c_tp, c_fn, c_fp, c_tn, cauc = fits[0]
    # Ranks are generic scores on the four binary patterns (00,01,10,11).
    all_orders = [
        s for s in it.product(range(4), repeat=4) if sorted(set(s)) == list(range(len(set(s))))
    ]
    match = mplus = cpred = mplus_ct_higher = finite_positive_logit_matches = rule_matches = 0
    p_ct1, p_ct0 = F(c_tp, c_tp + c_fp), F(c_fn, c_fn + c_tn)
    scores_seen = layouts = monotone_total = 0
    matched_values = set()
    for p, q in it.product(pattern_counts(n, e_tp, c_tp), pattern_counts(m, e_fp, c_fp)):
        layouts += 1
        for s in all_orders:
            hit = rounds(ranked_auc(p, q, s), z["combined_auc_printed"])
            scores_seen += 1
            if hit:
                match += 1
                matched_values.add(str(ranked_auc(p, q, s)))
            monotone = s[0] < min(s[1], s[2]) and max(s[1], s[2]) < s[3]
            if monotone:
                monotone_total += 1
            if hit and monotone:
                mplus += 1
            if hit and s[1] > s[2]:
                cpred += 1
                mplus_ct_higher += int(monotone)
                # Full support in all patterns is sufficient for a finite MLE.
                # The score for echo at zero, fitting intercept and CT, determines its sign.
                e_score_at_zero = e_tp - (p[2] + q[2]) * p_ct0 - (p[3] + q[3]) * p_ct1
                if monotone and min(p + q) > 0 and e_score_at_zero > 0:
                    finite_positive_logit_matches += 1
            if hit and s in ((0, 1, 1, 1), (0, 0, 0, 1)):
                rule_matches += 1
    # With equal coefficients, the two exclusive patterns have common probability u.
    # The score in the CT-minus-echo direction is (case margin delta - u * total margin delta)/2.
    cd, td = c_tp - e_tp, c_tp + c_fp - e_tp - e_fp
    score_at_u_endpoints = [F(cd, 2), F(cd - td, 2)]
    other_dens = [d for d in range(z["heterogeneous_n"], z["n"] + 1)
                  if rounds(100 * F(z["heterogeneous_n"], d), z["heterogeneous_percent_printed"])]
    assert other_dens == [69] and scores_seen == 5250 and monotone_total == 210
    assert (match, mplus, cpred, mplus_ct_higher, finite_positive_logit_matches, rule_matches) == (2, 2, 1, 1, 1, 0)
    return {
        "published_boundary_sentence_margins": marg(raw),
        "published_stated_boundary_margins": expected,
        "transpose_candidate": transpose,
        "permutations_of_published_counts_that_recover_margins": len(permuted),
        "transposed_boundary_association_control": chi_fisher(tuple(sum(transpose, []))),
        "heterogeneous_percent_on_n96": v(100 * F(z["heterogeneous_n"], z["n"])),
        "other_denominators_compatible_with_printed_percent_in_count_to_n_range": other_dens,
        "echo_sensitivity_percent": v(100 * F(e_tp, n)),
        "echo_specificity_percent": v(100 * F(e_tn, m)),
        "echo_binary_auc": v(eauc),
        "ct_binary_score_matches": len(fits),
        "ct_conditional_binary_cells_tp_fn_fp_tn": [c_tp, c_fn, c_fp, c_tn],
        "ct_conditional_binary_auc": v(cauc),
        "combined_binary_pattern_test": {
            "aggregate_layouts": layouts,
            "weak_orders_per_layout": len(all_orders),
            "layout_order_configurations": scores_seen,
            "strict_positive_additive_order_configurations": monotone_total,
            "all_order_matches": match,
            "positive_additive_order_matches": mplus,
            "order_matches_ct_coefficient_greater_than_echo": cpred,
            "positive_additive_order_matches_ct_coefficient_greater_than_echo": mplus_ct_higher,
            "finite_positive_unweighted_additive_logit_matches": finite_positive_logit_matches,
            "simple_binary_or_and_matches": rule_matches,
            "matching_exact_auc_values": sorted(matched_values),
            "unweighted_additive_logit_equal_beta_direction_score_range": sorted(map(v, score_at_u_endpoints))
        }
    }


def gao(g):
    assert sum(g["groups"][k] for k in ("cryo_persons", "forceps_persons")) == g["persons"]
    assert sum(g["groups"][k] for k in ("cryo_lesions", "forceps_lesions")) == g["lesions"]
    main = group_comparison(g["all_malignant"]["forceps"], g["all_malignant"]["cryo"])
    raw = g["distance_subgroup"]
    dij = group_comparison(raw["forceps"], raw["cryo"])
    raw = g["generation_subgroup"]
    gij = group_comparison(raw["forceps"], raw["cryo"])
    assert rounds(F(str(main["pearson_p"])), g["all_malignant"]["p_reported"])
    return {
        "navigation_per_lesion_percent": v(100 * F(g["lesions_located"], g["lesions"])),
        "all_malignant_forceps_then_cryo": main,
        "distance_subgroup_forceps_then_cryo": dij,
        "generation_subgroup_forceps_then_cryo": gij
    }


def wu(w):
    def infer(n, pct):
        return [k for k in range(n + 1) if rounds(100 * F(k, n), pct)]
    a = infer(w["manual_total"], w["manual_reach_percent"])
    b = infer(w["standard_total"], w["standard_reach_percent"])
    assert a == [59] and b == [20]
    main = group_comparison([a[0], w["manual_total"]], [b[0], w["standard_total"]])
    assert rounds(F(str(main["pearson_p"])), w["reach_p_reported"])
    return {"reach_counts_by_group": [a[0], b[0]], "reach_comparison_manual_then_standard": main,
            "diagnosed_overall_percent": v(100 * F(w["overall_diagnoses"],
                                                   w["manual_total"] + w["standard_total"]))}


def navigate(w):
    z = w["classified"]
    good, classified = z["tp"] + z["tn"], sum(z.values())
    eligible = w["attempted"] - w["deferred"]
    assert eligible - classified == w["navigation_unsuccessful"]
    assert w["attempted"] - w["navigation_completed_and_tissue_obtained"] == w["navigation_unsuccessful"]
    assert rounds(100 * F(good, eligible), w["table2_reference_for_12m_yield"])
    assert rounds(100 * F(z["tp"], z["tp"] + z["fn"]), w["table2_reference_for_sensitivity"])
    assert rounds(100 * F(z["tn"], z["tn"] + z["fn"]), w["table2_reference_for_negative_predictive_value"])
    return {
        "attempted_and_tissue_obtained_percent": v(100 * F(w["navigation_completed_and_tissue_obtained"], w["attempted"])),
        "primary_12m_yield_numerator_denominator": [good, eligible],
        "primary_12m_yield_percent": v(100 * F(good, eligible)),
        "binary_complete_case_accuracy_numerator_denominator": [good, classified],
        "binary_complete_case_accuracy_percent": v(100 * F(good, classified)),
        "case_selection_difference_pp": v(100 * (F(good, classified) - F(good, eligible))),
        "deferred_low_high_yield_percent": [v(100 * F(good, w["attempted"])),
                                           v(100 * F(good + w["deferred"], w["attempted"]))],
        "sensitivity_percent": v(100 * F(z["tp"], z["tp"] + z["fn"])),
        "negative_predictive_value_percent": v(100 * F(z["tn"], z["tn"] + z["fn"]))
    }


def veritas(w):
    a, b = [F(*w["confirmed_specific_diagnoses"][k]) for k in ("navigation", "transthoracic")]
    pa, pb = [F(*w["pneumothorax"][k]) for k in ("navigation", "transthoracic")]
    ca, cb = [F(*w["chest_tube_or_admission"][k]) for k in ("navigation", "transthoracic")]
    assert sum(k[1] for k in w["confirmed_specific_diagnoses"].values()) + w["follow_up_lost"] == w["analysis_n"]
    assert sum(k[1] for k in w["pneumothorax"].values()) == w["analysis_n"]
    return {"confirmed_percent": [v(100*a), v(100*b)],
            "confirmed_unadjusted_difference_pp": v(100*(a-b)),
            "pneumothorax_percent": [v(100*pa), v(100*pb)],
            "chest_tube_or_admission_percent": [v(100*ca), v(100*cb)],
            "published_p_noninferiority_and_superiority": [w["p_noninferiority"], w["p_superiority"]]}


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("aggregate-inputs.json")
    inp = json.load(sys.stdin) if path == "-" else json.loads(Path(path).read_text(encoding="utf-8"))
    out = {"zhao_2024": zhao(inp["zhao_2024"]), "gao_2025": gao(inp["gao_2025"]),
           "wu_2025": wu(inp["wu_2025"]), "navigate_12m": navigate(inp["navigate_12m"]),
           "veritas": veritas(inp["veritas"])}
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
