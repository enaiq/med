#!/usr/bin/env python3
"""Verify official published aggregates only; use the standard library."""
from fractions import Fraction as F
from pathlib import Path
from math import exp
import json

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
HALF = F(1, 20)
DEC = F(1, 10)

def show(f):
    return round(float(f), 9)

def bounds(printed):
    mid = F(printed)
    return (mid - HALF, mid + HALF)

def pct(k, n):
    return F(100 * k, n)

def counts(n, printed, mode="nearest"):
    mid = F(printed)
    if mode == "down":
        return [k for k in range(n + 1) if mid <= pct(k, n) < mid + DEC]
    lo, hi = bounds(printed)
    return [k for k in range(n + 1) if lo <= pct(k, n) <= hi]

def intersection(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])

def usual_affine_bounds(pos, neg, sens, spec):
    c, d = bounds(sens), bounds(spec)
    return [(pos * c[i] + neg * d[i]) / (pos + neg) for i in (0, 1)]

def implied_positive_pct(acc, sen, spe):
    vals = [
        100 * (a - p) / (s - p)
        for a in bounds(acc) for s in bounds(sen) for p in bounds(spe)
    ]
    return [show(min(vals)), show(max(vals))]

def evaluate(p, n, a, s, t):
    acc = counts(p + n, a)
    se, sp = counts(p, s), counts(n, t)
    pp = usual_affine_bounds(p, n, s, t)
    return {
        "pos_neg": [p, n],
        "true_positive_options": se,
        "true_negative_options": sp,
        "correct_total_options": acc,
        "combined_rate_window_pct": [show(q) for q in pp],
        "overlap_with_printed_accuracy_window": intersection(pp, bounds(a)),
        "exact_three_rate_matrices_TP_FN_TN_FP": [
            [u, p - u, v, n - v] for u in se for v in sp if u + v in acc
        ]
    }

def scope_scan(total, a, s, t):
    out = []
    for p in range(1, total):
        n = total - p
        for u in counts(p, s):
            for v in counts(n, t):
                out.append({
                    "rates_TP_P_TN_N": [u, p, v, n],
                    "accuracy_pct": show(pct(u + v, total)),
                    "matches_reported_accuracy_nearest": u + v in counts(total, a),
                    "matches_reported_accuracy_truncation": u + v in counts(total, a, "down")
                })
    return out

def n_audit(d):
    out = {}
    for row in d["cohorts"]:
        a, s, t = (row[x] for x in ("accuracy", "sensitivity", "specificity"))
        p, n = row["pos"], row["neg"]
        fwd = evaluate(p, n, a, s, t)
        rev = evaluate(n, p, a, s, t)
        out[row["name"]] = {
            "printed_accuracy_SE_SP_pct": [a, s, t],
            "printed_accuracy_window_pct": list(map(show, bounds(a))),
            "published_pheochromocytoma_fraction_pct": show(pct(p, p + n)),
            "implied_positive_fraction_pct": implied_positive_pct(a, s, t),
            "if_pheochromocytoma_positive": fwd,
            "if_adenoma_positive": rev
        }
        if row["name"] == "external_pooled":
            out[row["name"]]["hypothetical_redistribution_at_fixed_total"] = scope_scan(p + n, a, s, t)
        if row["name"] == "training_pooled":
            u, v = fwd["true_positive_options"][0], fwd["true_negative_options"][0]
            out[row["name"]]["accuracy_pct_from_TP_TN"] = show(pct(u + v, p + n))
            out[row["name"]]["accuracy_count_difference"] = fwd["correct_total_options"][0] - (u + v)
    out["people_and_lesion_bookkeeping"] = {
        "whole_study_people": d["whole_study_people"],
        "whole_study_lesions": d["whole_study_lesions"],
        "training_table1_demographic_counts": [sum(v) for v in d["training_table1_demographic_counts"]]
    }
    return out

def y_audit(d):
    p, n = d["pathology_positive"], sum(d["control_subgroups"])
    intercepts = list(map(F, d["same_model_intercepts"]))
    offs = intercepts[1] - intercepts[0]
    return {
        "pathology_pos_neg": [p, n],
        "binary_points_TP_TN": {
            q["name"]: [counts(p, q["sensitivity"]), counts(n, q["specificity"])] for q in d["workpoints"]
        },
        "intercept_delta_second_minus_first": show(offs),
        "odds_multiplier_of_intercept_delta": round(exp(float(offs)), 9),
        "reported_correlation_pairs": d["same_correlation_pairs"],
        "chinese_feature_labels": d["chinese_results_feature_labels"],
        "english_feature_labels": d["english_abstract_feature_labels"]
    }

n = n_audit(data["n2022"])
y = y_audit(data["y2015"])
assert len(n["external_pooled"]["hypothetical_redistribution_at_fixed_total"]) == 1
assert n["external_pooled"]["hypothetical_redistribution_at_fixed_total"][0]["rates_TP_P_TN_N"] == [20, 31, 48, 53]
assert n["training_pooled"]["accuracy_count_difference"] == 4
assert n["training_group2"]["if_adenoma_positive"]["exact_three_rate_matrices_TP_FN_TN_FP"] == [[66, 7, 60, 9]]
assert all(not n[name][role]["overlap_with_printed_accuracy_window"] for name in ("external_pooled", "training_pooled") for role in ("if_pheochromocytoma_positive", "if_adenoma_positive"))
assert y["binary_points_TP_TN"]["second_single"] == [[45], [125]]
print(json.dumps({"Niu_2022": n, "Yao_2015": y}, indent=2, ensure_ascii=False))
