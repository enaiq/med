#!/usr/bin/env python3
"""Reproduce the printed aggregate diagnostic and literature-review counts."""
from fractions import Fraction as F
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
z = d["bmc"]
w = d["wjg"]
P, N = (z["registered_adult_cases"][k] for k in ("bdtt", "hilar_cc"))

def emit(x):
    return round(float(x), 9)

def ratio(k, n):
    return F(100 * k, n)

def window(v, digits):
    eta = F(1, 2 * 10 ** digits)
    return (max(F(0), F(v) - eta), min(F(100), F(v) + eta))

def within(x, limits):
    return limits[0] <= x <= limits[1]

def candidate_counts(n, limits):
    return [k for k in range(n + 1) if within(ratio(k, n), limits)]

aw, sw, tw = (window(q["pct"], q["digits"]) for q in z["score_published"])

def sum_rate(p, n, s, t):
    return (p * s + n * t) / (p + n)

def combine(p, n):
    return [sum_rate(p, n, sw[i], tw[i]) for i in (0, 1)]

def arm(p, n):
    u, v = combine(p, n)
    return {
        "reference_positive_negative": [p, n],
        "continuous_accuracy_from_published_two_conditionals_pct": [emit(u), emit(v)],
        "overlap_with_accuracy_printed": max(u, aw[0]) <= min(v, aw[1]),
        "true_positive_options": candidate_counts(p, sw),
        "true_negative_options": candidate_counts(n, tw),
        "correct_total_options": candidate_counts(p + n, aw),
    }

def exact_matrices(pmax, nmax):
    b = []
    for p in range(1, pmax + 1):
        for tp in candidate_counts(p, sw):
            for n in range(1, nmax + 1):
                for tn in candidate_counts(n, tw):
                    a = ratio(tp + tn, p + n)
                    if within(a, aw):
                        b.append({"TP_FN_TN_FP": [tp, p - tp, tn, n - tn], "N": p + n,
                            "accuracy_sensitivity_specificity_pct": [emit(a), emit(ratio(tp, p)), emit(ratio(tn, n))]})
    return b

first = arm(P, N)
reverse = arm(N, P)
cand = exact_matrices(P, N)
counts = z["preoperative_primary_reports"]
assert sum(counts[k] for k in ("bdtt_match", "bdtt_reported_as_hilar_cc", "bdtt_other")) == P
assert counts["hilar_cc_match"] + counts["hilar_cc_other"] == N
flows = z["earlier_bdt_cases"]
assert flows["peripheral_bdtt"] + flows["hilar_bdtt"] == flows["all_bdtt"]
assert not first["overlap_with_accuracy_printed"] and not reverse["overlap_with_accuracy_printed"]
assert first["true_positive_options"] == [58] and first["true_negative_options"] == [] and first["correct_total_options"] == []
assert [g["TP_FN_TN_FP"] for g in cand] == [[43, 0, 37, 3]]
g = w["comparison_table"]
known = sum(row["n"] for row in g if row["n"] is not None)
assert len(g) == w["stated_studies"] == 5
assert known == w["stated_total"] == 151
assert known + w["ref13_original_title_n"] == 156
assert all(within(ratio(row["misclassified"], row["n"]), window(row["pct"], 1)) for row in g if row["n"])
assert within(ratio(counts["bdtt_reported_as_hilar_cc"], P), window(g[0]["pct"], 1))

res = {
    "BMC_original": {
        "printed_pct_windows_A_Se_Sp": [[emit(x) for x in a] for a in (aw, sw, tw)],
        "pathology_HBDTT_positive": first,
        "role_reversal_sensitivity_check": reverse,
        "minimum_gap_pp_in_original_direction": emit(aw[0] - combine(P, N)[1]),
        "adjacent_TN_percentages_71_and_72": [emit(ratio(k, N)) for k in (71, 72)],
        "adjacent_classified_correct_percentages_130_and_131": [emit(ratio(k, P + N)) for k in (130, 131)],
        "conditioned_on_class_counts_at_most_58_and_77": cand,
        "original_pre_scoring_reports": {
            "HBDTT_recalled_as_HBDTT_pct": emit(ratio(counts["bdtt_match"], P)),
            "HBDTT_mislabeled_as_hilar_CC_pct": emit(ratio(counts["bdtt_reported_as_hilar_cc"], P)),
            "pathology_hilar_CC_matched_pct": emit(ratio(counts["hilar_cc_match"], N))
        }
    },
    "WJG_review": {
        "reported_study_count": w["stated_studies"],
        "explicit_numbers_of_patients_in_table": [row["n"] for row in g],
        "sum_of_rows_with_printed_patient_counts": known,
        "expanded_sum_of_article_counts_using_ref_13_aggregate_title": known + w["ref13_original_title_n"],
        "ref13_first_author_labels_table_reference_original": [w[k] for k in ("table_first_author_name", "bibliography_first_author_name", "original_full_first_author_name")],
        "visible_count_percentages_by_reference_no": {str(row["ref"]): emit(ratio(row["misclassified"], row["n"])) for row in g if row["n"]}
    }
}
print(json.dumps(res, indent=2, ensure_ascii=False))
