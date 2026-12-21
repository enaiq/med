#!/usr/bin/env python3
"""Verify adult aggregate text and counts as published, using exact ratios."""
from fractions import Fraction as F
from pathlib import Path
import json
data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
q, y = (data[k] for k in ("hezhejiang", "fudan"))

def pct(a, b):
    return F(100 * a, b)

def emit(x):
    return round(float(x), 9)

def nearest_pct(a, b, places):
    p = pct(a, b)
    scale = 10 ** places
    return float(F(int(p * scale + F(1, 2)), scale))

def truncate_pct(a, b, places):
    p = pct(a, b)
    scale = 10 ** places
    return float(F(int(p * scale), scale))

def columns(a):
    return [sum(c) for c in zip(*a)]

assert sum(q["hcc_symptom_subtypes"]) == q["hcc_symptom_present"]
hcc_n = q["patients"]["hcc"]
symptomatic_sum = q["hcc_symptom_absent"] + q["hcc_symptom_present"]
assert hcc_n == 50 and symptomatic_sum == 56
assert min(q["ranges"]["hea"] + q["ranges"]["hcc"]) >= 18
assert y["patient_age_range"][0] >= 18
assert sum(y["people_with_1_2_3_foci"]) == y["patients"]
n = y["abstract_total_lesions"]
computed_lesion_total = sum(k * x for k, x in enumerate(y["people_with_1_2_3_foci"], 1))
assert computed_lesion_total == n == sum(y["results_and_table_counts"])
zh, en = (sum(y[k]) for k in ("abstract_counts_zh", "abstract_counts_en"))
assert zh == en == 151
assert sum(y["original_imaging_classes_counts"]) == n
sp = [nearest_pct(x, n, 1) for x in y["results_and_table_counts"]]
assert sp == y["results_subtype_percentages"]
rt = y["original_imaging_classes_counts"]
diag = [[k, emit(pct(k, n)), target, nearest_pct(k, n, 1), truncate_pct(k, n, 1)]
        for k, target in zip(rt, y["original_imaging_classes_percentages"])]
assert diag[1][3] == 41.1 and diag[0][4] == 43.2

rows = {}
for name, row in y["label_rows"].items():
    a = row["table3_none_contain_by_HAML_subtype"]
    b = row["table4_none_contain_by_size_group"]
    rp = row["results_present_by_subtype"]
    assert list(map(sum, a)) == y["results_and_table_counts"]
    assert columns(a) == columns(b)
    cols = ["first" if u == r else "second" if v == r else "neither" for (u, v), r in zip(a, rp)]
    rows[name] = {
        "table3_counts_by_subtype_and_table4_by_size": [a, b],
        "pooled_columns_each_table": columns(a),
        "results_presence_corresponds_to_printed_column": cols,
        "presence_as_results_by_HAML_subtype_pct": [emit(pct(r, u + v)) for (u, v), r in zip(a, rp)],
        "presence_as_table_label_by_HAML_subtype_pct": [emit(pct(v, u + v)) for u, v in a],
        "presence_as_first_column_by_size_pct": [emit(pct(u, u + v)) for u, v in b],
        "presence_as_second_column_by_size_pct": [emit(pct(v, u + v)) for u, v in b]
    }
assert rows["feeding"]["results_presence_corresponds_to_printed_column"] == ["first", "first"]
assert rows["early_draining"]["results_presence_corresponds_to_printed_column"] == ["first", "first"]
assert rows["capsule_control"]["results_presence_corresponds_to_printed_column"] == ["second", "second"]

out = {
    "QIMS_Zhejiang": {
        "declared_hcc_n": hcc_n,
        "present_and_absent_sum": symptomatic_sum,
        "excess_over_declared_hcc_n": symptomatic_sum - hcc_n,
        "sum_of_symptom_detail_categories": sum(q["hcc_symptom_subtypes"]),
        "conditional_absent_if_present_19": hcc_n - q["hcc_symptom_present"],
        "conditional_present_if_absent_37": hcc_n - q["hcc_symptom_absent"]
    },
    "Fudan": {
        "printed_patient_lesion_totals": [y["patients"], n],
        "foci_from_patient_frequency_bands": computed_lesion_total,
        "joined_abstract_subtype_counts_zh_en": [zh, en],
        "body_and_table_subtype_counts": y["results_and_table_counts"],
        "body_and_table_subtype_pct_nearest_1dp": sp,
        "initial_imaging_label_counts_exact_pct_printed_pct_nearest_1dp_truncated_1dp": diag,
        "matched_table_3_and_4_columns": rows
    },
    "citation_roles": data["lineage"]
}
print(json.dumps(out, indent=2, ensure_ascii=False))
