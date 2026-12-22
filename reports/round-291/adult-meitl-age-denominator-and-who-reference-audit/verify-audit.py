#!/usr/bin/env python3
"""Reproduce the published aggregate count checks, without patient data."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
group = data["cai"]
total = group["n"]

def pct(n, d):
    value = Decimal(n) * 100 / Decimal(d)
    return str(value.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

age_rows = [
    {
        **row, "count_over_total_percent": pct(row["n"], total),
        "compatible_integer_numerators_at_total": [
            k for k in range(total + 1) if pct(k, total) == row["percent"]
        ],
    }
    for row in group["age_table"]
]
controls = [
    {**row, "recomputed_percent": pct(row["n"], total)}
    for row in [*group["controls"], {"label": "small bowel involved", **group["small_bowel_involvement"]}]
]
who = data["who"]
assert who["cited"]["volume"] == who["entity_listing"]["volume"]
assert who["cited"]["pages"][1] + 1 == who["entity_listing"]["pages"][0]
assert who["entity_listing"]["pages"][0] <= who["entity_listing"]["table_printed_page"] <= who["entity_listing"]["pages"][1]
published_sum = sum(row["n"] for row in age_rows)
print(json.dumps({
    "total": total,
    "published_age_counts_sum": published_sum,
    "published_age_sum_minus_total": published_sum - total,
    "complement_to_printed_older_count": total - age_rows[0]["n"],
    "recomputed_age_rows": age_rows,
    "recomputed_controls": controls,
    "who_same_volume_comparison": who,
}, indent=2, ensure_ascii=False, sort_keys=True))
