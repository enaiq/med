#!/usr/bin/env python3
"""Check group-level published fractions and age-label logic."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def percent(n, d):
    return (100 * Decimal(n) / Decimal(d)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

results = []
for row in data["rows"]:
    value = percent(row["count"], row["denominator"])
    results.append({
        **row,
        "recomputed_percent": str(value),
        "recomputed_minus_printed_pp": str(value - Decimal(row["published"])),
        "compatible_integer_numerators_at_denominator": [
            k for k in range(row["denominator"] + 1)
            if percent(k, row["denominator"]) == Decimal(row["published"])
        ],
    })

age_comparison = [
    {"age": age, "gt_60": age > 60, "ge_60": age >= 60}
    for age in (59, 60, 61)
]
print(json.dumps({
    "group_n": data["gi_involvement_group_n"],
    "published_age_label_comparison": data["age_threshold_labels"],
    "age_label_truth_table_examples": age_comparison,
    "rows": results,
}, ensure_ascii=False, sort_keys=True, indent=2))
