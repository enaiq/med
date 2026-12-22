#!/usr/bin/env python3
"""Reproduce published aggregate arithmetic only."""
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
import json

raw = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
f = raw["fan"]
e = raw["ensor_scope_control"]
h = f["headers"]
denoms = [h["total"], h["primary_cervical_lymphoma"], h["other_cervical_tumors"]]
input_rows = f["table1_seer_stage"]
col_sums = [sum(row["counts"][i] for row in input_rows) for i in range(3)]

def percent(n, d, precision="0.1"):
    return str((100 * D(n) / D(d)).quantize(D(precision), rounding=ROUND_HALF_UP))

rows = []
for row in input_rows:
    total, pcl, other = row["counts"]
    printed = row["printed_percent"]
    complement = total - pcl
    columns_pct = [percent(v, d) for v, d in zip(row["counts"], denoms)]
    pct_other_sum = percent(other, col_sums[2])
    pct_complement = percent(complement, denoms[2])
    rows.append({
        "stage": row["stage"],
        "printed_counts": row["counts"],
        "printed_percent": printed,
        "sum_of_two_groups": pcl + other,
        "sum_of_two_groups_minus_total": pcl + other - total,
        "conditional_other_from_total_minus_pcl": complement,
        "rounded_percent_at_headline_denominators": columns_pct,
        "other_percent_using_printed_sum": pct_other_sum,
        "other_complement_percent_using_headline": pct_complement,
        "other_published_count_percent_detail": percent(other, denoms[2], "0.0001"),
        "other_complement_percent_detail": percent(complement, denoms[2], "0.0001"),
    })

assert sum(denoms[1:]) == denoms[0]
assert col_sums == [92854, 206, 92674]
assert [r["sum_of_two_groups_minus_total"] for r in rows] == [14, 6, 6, 0]
assert all(r["rounded_percent_at_headline_denominators"] == r["printed_percent"] for r in rows)
assert all(r["other_percent_using_printed_sum"] == r["other_complement_percent_using_headline"]
           == r["printed_percent"][2] for r in rows)
known = sum(e["table3_seer_known_stage_counts"])
assert known == 187 and known + e["table3_seer_missing_stage_count"] == e["uterine_dlbcl_cases"]
out = {
    "fan_denominator_order": ["all_cervical_tumors", "all_histologies_primary_cervical_lymphoma", "other_cervical_tumors"],
    "headers": denoms,
    "printed_stage_column_sums": col_sums,
    "printed_stage_column_sum_minus_header": [c - d for c, d in zip(col_sums, denoms)],
    "conditional_other_counts_sum": sum(r["conditional_other_from_total_minus_pcl"] for r in rows),
    "rows": rows,
    "histology_context_only": {
        "dlbcl_count": f["section_3_1_dlbcl_count"],
        "whole_pcl_denominator": denoms[1],
        "dlbcl_percent_of_all_pcl": percent(f["section_3_1_dlbcl_count"], denoms[1])
    },
    "ensor_scope_control": {"known_stage_sum": known, "known_plus_missing": known + e["table3_seer_missing_stage_count"]}
}
print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))
