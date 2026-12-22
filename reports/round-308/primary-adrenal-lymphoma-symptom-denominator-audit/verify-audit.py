#!/usr/bin/env python3
"""Recompute published aggregate fractions with exact arithmetic."""
from pathlib import Path
from fractions import Fraction
import json

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
main = data["main"]
control = data["independent_scope_control"]
n = main["total_primary_adrenal_lymphoma_all_types"]
assert sum(main["centers"].values()) == sum(main["histology_counts"].values()) == n
assert sum(control["histology_counts"].values()) == control["total_primary_adrenal_lymphoma_all_types"]
assert control["age_range_years"][0] >= 18
def pct(x, d):
    return Fraction(100*x, d)
def nearest_nonnegative_integer(v):
    shifted = v + Fraction(1, 2)
    return shifted.numerator // shifted.denominator
rows = []
for row in main["fields"]:
    value = pct(row["numerator"], row["printed_denominator"])
    rounded = nearest_nonnegative_integer(value)
    rows.append({**row, "percentage_exact_rational": str(value),
                 "percentage_numeric": float(value), "round_nearest_integer": rounded,
                 "matches_printed_percentage": rounded == row["printed_integer_percent"]})
case = main["fields"][0]
k = case["numerator"]
target = case["printed_integer_percent"]
matches = [d for d in range(k, n + 1) if nearest_nonnegative_integer(pct(k, d)) == target]
assert [x["matches_printed_percentage"] for x in rows] == [False, True, True]
assert rows[0]["round_nearest_integer"] == 26 and matches == [26]
print(json.dumps({
    "doi": main["doi"], "published_all_types_n": n,
    "adult_scope_control_n": control["total_primary_adrenal_lymphoma_all_types"],
    "adult_scope_control_DLBCL_n": control["histology_counts"]["DLBCL"],
    "fields": rows,
    "denominators_up_to_published_n_compatible_with_target_if_equal_weight": matches,
    "target_if_using_printed_overall_n_percentage_numeric": float(pct(k, n)),
}, ensure_ascii=False, sort_keys=True, indent=2))
