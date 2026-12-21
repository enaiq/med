#!/usr/bin/env python3
"""Reproduce printed aggregate checks for round 278."""
from decimal import Decimal, ROUND_HALF_UP
import json
from math import erfc, sqrt
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
x = data["yang"]
y = data["pku3"]
(a, b), (c, d) = x["published_lesion_count_grid"]
n = a + b + c + d
stat = n * (a * d - b * c) ** 2 / ((a+b) * (c+d) * (a+c) * (b+d))
p = erfc(sqrt(stat / 2))
def pct(k, n):
    return str((100 * Decimal(k) / Decimal(n)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

o = {
 "round": data["round"],
 "yang": {
    "lesion_grid_row_sums": [a+b,c+d],
    "lesion_grid_col_sums": [a+c,b+d],
    "lesion_grid_n": n,
    "pearson_chi_square_df1": round(stat, 9),
    "pearson_p_df1": round(p, 9),
    "table_chi_square_display": format(stat, ".2f"),
    "table_p_display": format(p, ".3f"),
    "printed_grade_total": sum(x["printed_pathology_grades"]),
 },
 "pku3": {
    "connector_pair_in_results_intermediate_high": [y["results_stratum_connector"][k] for k in ("intermediate","high")],
    "connector_pair_in_caption_intermediate_high": [y["caption_stratum_connector"][k] for k in ("intermediate","high")],
    "second_primary_patients_percent": pct(y["second_primary_patients"],y["n"]),
    "local_recurrence_patients_percent": pct(y["local_recurrence_patients"],y["n"]),
 }
}
print(json.dumps(o, ensure_ascii=False, indent=2, sort_keys=True))
