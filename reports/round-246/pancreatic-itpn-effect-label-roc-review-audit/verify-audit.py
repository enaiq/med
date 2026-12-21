#!/usr/bin/env python3
"""Offline verification from publicly printed clinical aggregates only."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = Decimal
data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pct(num, den):
    return D(num) * 100 / D(den)

def show(x, places):
    return format(x.quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP), "f")

def candidate_count(printed, denom):
    places = len(printed.split(".")[-1])
    return [k for k in range(denom + 1) if show(pct(k, denom), places) == printed]

def as_part(a, b):
    return {"count": a, "denominator": b, "percent": show(pct(a, b), 9)}

def eval_role(positive, negative, npos, nneg, se, sp):
    tps = candidate_count(se, npos)
    tns = candidate_count(sp, nneg)
    solutions = [
        {
            "TP": a, "FN": npos - a, "TN": b, "FP": nneg - b,
            "sensitivity": as_part(a, npos), "specificity": as_part(b, nneg),
            "accuracy": as_part(a + b, npos + nneg),
            "complete_relabeling_sensitivity": as_part(b, nneg),
            "complete_relabeling_specificity": as_part(a, npos),
        }
        for a in tps for b in tns
    ]
    return {"positive": positive, "negative": negative,
            "TP_candidates": tps, "TN_candidates": tns, "four_cell_solutions": solutions}

def squares(a, c, n1, n2):
    b, d = n1 - a, n2 - c
    N = n1 + n2
    det = D(abs(a * d - b * c))
    den = D(n1 * n2 * (a + c) * (b + d))
    return D(N) * det**2 / den, D(N) * max(D(0), det - D(N)/2)**2 / den

x = data["changhai_2024"]
a, b = x["pathologic_groups"]["ITPN"], x["pathologic_groups"]["IPMN"]
se, sp = x["same_abstract_ROC"]["sensitivity_percent"], x["same_abstract_ROC"]["specificity_percent"]
r_itpn = eval_role("ITPN", "IPMN", a, b, se, sp)
r_ipmn = eval_role("IPMN", "ITPN", b, a, se, sp)
subset_se = [[k, d] for d in range(1, a + 1) for k in candidate_count(se, d)]
subset_sp = [[k, d] for d in range(1, b + 1) for k in candidate_count(sp, d)]
assert r_itpn["TP_candidates"] == r_itpn["TN_candidates"] == []
assert len(r_ipmn["four_cell_solutions"]) == 1
assert r_ipmn["TP_candidates"] == [60] and r_ipmn["TN_candidates"] == [22]
assert subset_se == [[15, 17]] and subset_sp == [[11, 14], [22, 28], [33, 42], [44, 56]]
controls = []
for i, h in enumerate(x["comparison_control_counts_in_publication_order"]):
    pearson, yates = squares(h["positive_ITPN"], h["positive_IPMN"], a, b)
    printed = h["printed_chi_square"]
    assert show(pearson if i < 4 else yates, 2) == printed
    controls.append({"counts": [h["positive_ITPN"], h["positive_IPMN"]],
                     "printed": printed, "pearson_chi_square": show(pearson, 9),
                     "yates_chi_square": show(yates, 9),
                     "rounded_match": "Pearson" if i < 4 else "Yates"})

z = data["histopathology_review"]
male, female = z["results_counts"]["male"], z["results_counts"]["female"]
sex_n = z["documented_sex_n"]
assert male + female == sex_n and z["patients"] + z["patients_with_local_relapse_counted_in_lesion_field"] == z["lesions"]
t = z["table1_printed_percent"]
y = z["results_printed_percent"]
table_total = D(t["male"]) + D(t["female"])
assert table_total == D("101.0")
assert D(t["female"]) - D(y["female"]) == D("1.0")

out = {
    "changhai_roc": {
        "conditions": ["full published cohorts", "one equally weighted decision per patient",
                       "same ROC working point", "normal one-decimal rounding"],
        "class_labels": [r_itpn, r_ipmn],
        "possible_subgroup_count_fractions_within_margins_if_ITPN_positive": {
            "sensitivity": subset_se, "specificity": subset_sp},
    },
    "changhai_independent_binary_comparison_controls": controls,
    "published_regression_labels": {"by_method_ordinary_binary_logistic": "exponentiated coefficient is OR",
                                    "label_printed_in_results": x["result_label"],
                                    "labelled_estimates": x["labelled_estimates"]},
    "histopathology_review": {
        "table_sex_total_percent": show(table_total, 1),
        "text_sex_total_percent": show(D(y["male"]) + D(y["female"]), 1),
        "table_minus_text_female_percentage_points": show(D(t["female"]) - D(y["female"]), 1),
        "count_sum": sex_n, "male": as_part(male, sex_n), "female": as_part(female, sex_n),
        "one_decimal_raw": {"male": show(pct(male, sex_n), 1), "female": show(pct(female, sex_n), 1)},
        "distinct_units": {"lesions": z["lesions"], "people": z["patients"], "sex_recorded_people": sex_n,
                           "local_relapse_people_reported_in_lesion_total": z["patients_with_local_relapse_counted_in_lesion_field"]},
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
