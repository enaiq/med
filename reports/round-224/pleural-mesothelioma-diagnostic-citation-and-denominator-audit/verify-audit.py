#!/usr/bin/env python3
"""Test explicitly published aggregate counts; no patient-level model or inputs."""

from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import exp
from pathlib import Path
import json

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def display_fraction(value, digits=1):
    number = Decimal(value.numerator) / Decimal(value.denominator)
    return float(number.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP))


def binary_counts(tp, fn, tn, fp, digits):
    total = tp + fn + tn + fp
    return [display_fraction(v, digits) for v in (
        Fraction(100 * tp, tp + fn), Fraction(100 * tn, tn + fp),
        Fraction(100 * (tp + tn), total))]


def cohort_block(table, subtype_totals):
    rows = table["count_by_subtype"]
    rowsums = [sum(row) for row in rows]
    coltotals = list(map(sum, zip(*rows)))
    assert rowsums == subtype_totals and coltotals == table["row_totals"]
    total = sum(rowsums)
    chi = sum(
        (Fraction(obs) - expect) ** 2 / expect
        for row, n in zip(rows, rowsums)
        for obs, c in zip(row, coltotals)
        for expect in [Fraction(n * c, total)]
    )
    df = len(coltotals) - 1
    assert df in {2, 4}
    s = float(chi) / 2.0
    p = exp(-s) * (1 if df == 2 else 1 + s)
    assert round(p, 3) == table["printed_p"]
    pct = [display_fraction(Fraction(100 * v, rowsums[0])) for v in rows[0]]
    printed = table["printed_epithelioid_percent"]
    return {
        "totals_checked": rowsums,
        "epithelioid_displayed_cell_percent": printed,
        "epithelioid_recomputed_cell_percent": pct,
        "epithelioid_displayed_sum_pct": round(sum(printed), 1),
        "epithelioid_recomputed_sum_pct": round(sum(pct), 1),
        "pearson_chisquare": round(float(chi), 10),
        "df": df,
        "recomputed_p": round(p, 10),
        "published_p": table["printed_p"],
    }


z = data["zhang_ct_table5"]
assert z["ct_evaluable_total"] == sum(z["subtype_totals"])
h = data["hallifax_ct"]
tp, tn = h["true_positive"], h["true_negative"]
fn, fp = h["reference_positive"] - tp, h["reference_negative"] - tn
assert tp + fn + tn + fp == h["n"]
hallifax_rates = binary_counts(tp, fn, tn, fp, 0)
assert hallifax_rates[:2] == h["published_sensitivity_specificity_pct"]
d = data["dubreuil_abstract"]
n = d["n"]
candidates = []
for n_pos in range(1, n):
    n_neg = n - n_pos
    for candidate_tp in range(n_pos + 1):
        for candidate_tn in range(n_neg + 1):
            cells = [candidate_tp, n_pos - candidate_tp, candidate_tn, n_neg - candidate_tn]
            if binary_counts(*cells, 0) == d["printed_sensitivity_specificity_accuracy_pct"]:
                candidates.append(cells)
assert candidates == [[12, 2, 8, 1]]

result = {
    "binary_cell_order": ["TP", "FN", "TN", "FP"],
    "zhang_ct_table5": {
        name: cohort_block(z[name], z["subtype_totals"])
        for name in ("laterality", "pleural_thickening")
    },
    "hallifax_any_pleural_malignancy_vs_benign": {
        "aggregate_cells": [tp, fn, tn, fp],
        "exact_pct": [
            100 * tp / (tp + fn),
            100 * tn / (tn + fp),
            100 * (tp + tn) / (tp + fn + tn + fp),
        ],
        "whole_percent_display": hallifax_rates,
    },
    "dubreuil_peritoneal_subtypes": {
        "printed_sensitivity_specificity_accuracy_pct": d["printed_sensitivity_specificity_accuracy_pct"],
        "conditional_same_unweighted_n23_integer_candidates": candidates,
    },
}
assert result["zhang_ct_table5"]["laterality"]["epithelioid_displayed_sum_pct"] == 120.0
assert result["zhang_ct_table5"]["pleural_thickening"]["epithelioid_displayed_sum_pct"] == 106.0
print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))
