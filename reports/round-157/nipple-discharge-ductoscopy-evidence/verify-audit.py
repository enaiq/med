#!/usr/bin/env python3
"""Recompute source-linked aggregate diagnostic tables without network or datasets."""
import json
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path


def nearest(x, decimals):
    t = x * (10 ** decimals) + F(1, 2)
    return F(t.numerator // t.denominator, 10 ** decimals)


def matches(x, display):
    if x is None:
        return False
    d = len(display.partition(".")[2])
    return nearest(x, d) == F(display)


def ratio(a, b):
    return F(a, b) if b else None


def metrics(q):
    tp, fn, fp, tn = q
    return [ratio(100 * tp, tp + fn), ratio(100 * tn, tn + fp),
            ratio(100 * (tp + tn), sum(q)), ratio(100 * tp, tp + fp),
            ratio(100 * tn, tn + fn)]


def rounded_metrics(q):
    return [float(nearest(x, 2)) if x is not None else None for x in metrics(q)]


def find_fixed(pos, neg, display):
    return [
        [tp, pos - tp, neg - tn, tn]
        for tp in range(pos + 1) if matches(F(100 * tp, pos), display[0])
        for tn in range(neg + 1) if matches(F(100 * tn, neg), display[1])
        if all(x is None or matches(v, x)
               for v, x in zip(metrics([tp, pos - tp, neg - tn, tn]), display))
    ]


def kappa(q):
    tp, fn, fp, tn = q
    n = sum(q)
    agreement = F(tp + tn, n)
    chance = F((tp + fn) * (tp + fp) + (fp + tn) * (fn + tn), n * n)
    return (agreement - chance) / (1 - chance) if chance < 1 else None


def with_kappa(se, sp, kap, max_n):
    poss = [(n, tp) for n in range(1, max_n) for tp in range(n + 1)
            if matches(F(100 * tp, n), se)]
    negs = [(n, tn) for n in range(1, max_n) for tn in range(n + 1)
            if matches(F(100 * tn, n), sp)]
    return [q for p, tp in poss for n, tn in negs if p + n <= max_n
              and matches(kappa(q := [tp, p - tp, n - tn, tn]), kap)]


def exact_mcnemar(b, c):
    d = b + c
    return min(F(1), F(2 * sum(comb(d, j) for j in range(min(b, c) + 1)), 2 ** d))


def mcnemar_from_correct_totals(n, a, b):
    vals = [exact_mcnemar(a - x, b - x) for x in range(max(0, a + b - n), min(a, b) + 1)]
    return [round(float(min(vals)), 8), round(float(max(vals)), 8)]


def or_bounds(pos, neg, q1, q2):
    return {
        "TP": [max(q1[0], q2[0]), min(pos, q1[0] + q2[0])],
        "FP": [max(q1[2], q2[2]), min(neg, q1[2] + q2[2])],
    }


raw = json.load(sys.stdin if "--stdin" in sys.argv else
                Path(__file__).with_name("aggregate-inputs.json").open(encoding="utf-8"))
ha, fu, li, luo = (raw[k] for k in ("yan_2021", "fu_2015", "lian_2018", "luo_2023"))
pos, neg = ha["reference_positive_negative_breasts"]
h = {k: find_fixed(pos, neg, v) for k, v in ha["abstract_display_pct"].items()}
assert h["ultrasound_and_all_five"] == []
assert len(h["ultrasound_without_NPV"]) == len(h["ductoscopy"]) == len(h["combined_OR"]) == 1
h_table = ha["printed_table"]
bounds = or_bounds(pos, neg, h["ultrasound_without_NPV"][0], h["ductoscopy"][0])
tn_min, tn_max = neg - bounds["FP"][1], neg - bounds["FP"][0]
assert bounds["TP"][0] <= h_table["combined_OR"][0] <= bounds["TP"][1]
assert bounds["FP"][0] <= h_table["combined_OR"][2] <= bounds["FP"][1]
assert h["combined_OR"][0][2] < bounds["FP"][0]
fpos, fneg = fu["printed_pathology_positive_negative_patients"]
ft = fpos + fneg
f = {k: [q for p in range(1, ft) for q in find_fixed(p, ft - p, v)]
     for k, v in fu["display_pct"].items()}
assert all(len(ss) == 1 for ss in f.values())
fpairs = [sum((x[0][0], x[0][3])) for x in f.values()]
l = {k: with_kappa(*row, li["enrolled_patients"]) for k, row in li["display_se_sp_kappa"].items()}
assert all(len(ss) == 1 for ss in l.values())
pp, nn = luo["reference_positive_negative_patients"]
m = {k: find_fixed(pp, nn, v) for k, v in luo["display_pct"].items()}
assert all(len(ss) == 1 for ss in m.values())
m_bounds = or_bounds(pp, nn, m["CTC"][0], m["ductoscopy"][0])
assert m_bounds["TP"][0] <= m["combined"][0][0] <= m_bounds["TP"][1]
assert m_bounds["FP"][0] <= m["combined"][0][2] <= m_bounds["FP"][1]
print(json.dumps({
  "yan_2021": {
    "abstract_matches_at_fixed_denominators_TP_FN_FP_TN": h,
    "table_recalculated_pct_order_Se_Sp_Acc_PPV_NPV": {k: rounded_metrics(q) for k, q in h_table.items()},
    "any_positive_OR_TP_FP_bounds_from_single_test_margins": bounds,
    "any_positive_OR_possible_specificity_pct_range": [
      round(100 * tn_min / neg, 8), round(100 * tn_max / neg, 8)
    ],
    "any_positive_OR_possible_accuracy_pct_range": [
      round(100 * (bounds["TP"][0] + tn_min) / (pos + neg), 8),
      round(100 * (bounds["TP"][1] + tn_max) / (pos + neg), 8)
    ],
    "abstract_minus_table_TN": h["combined_OR"][0][3] - h_table["combined_OR"][3],
  },
  "fu_2015": {
    "matches_at_printed_pathology_38_4": {k: len(find_fixed(fpos, fneg, v))
                                        for k, v in fu["display_pct"].items()},
    "matches_among_all_possible_positive_negative_counts_at_n42_TP_FN_FP_TN": f,
    "ordinary_paired_two_sided_exact_mcnemar_accuracy_p_range_if_common_correctness": (
      mcnemar_from_correct_totals(ft, *fpairs)
    ),
  },
  "lian_2018": {
    "aggregate_tables_matching_Se_Sp_Kappa_TP_FN_FP_TN": l,
    "implied_totals": {k: sum(v[0]) for k, v in l.items()},
    "recalculated_kappa": {k: round(float(kappa(v[0])), 8) for k, v in l.items()},
  },
  "luo_2023": {
    "positive_control_exact_matches_TP_FN_FP_TN": m,
    "positive_control_OR_compatible_marginal_ranges": m_bounds,
    "combined_false_positives": m["combined"][0][2],
  },
}, indent=2, sort_keys=True))
