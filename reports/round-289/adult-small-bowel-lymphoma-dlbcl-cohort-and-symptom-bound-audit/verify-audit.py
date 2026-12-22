#!/usr/bin/env python3
"""Recompute subset bounds and book-keeping checks from published totals."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path
d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
x, y = d["tian"], d["chen"]
n, s = x["baseline_n"], x["survival_n"]
p, observed = x["baseline_B_positive"], x["survival_B_positive"]
assert x["adult_ages_actual_years"][0] >= 18
assert sum(x["baseline_site_counts"].values()) == n
assert sum(x["survival_site_counts"]) == s == x["survival_B_positive"] + x["survival_B_negative"]
assert sum(x["baseline_dlbcl_cells"]) == x["baseline_dlbcl_count"]
max_removed = n - s
min_retained_positive = max(0, p - max_removed)
max_retained_non_positive = min(s, n - p)
assert min_retained_positive == 12
assert min_retained_positive - observed == x["survival_B_negative"] - max_retained_non_positive == 4
def roundpct(a, b):
    return (D(a)*100/D(b)).quantize(D("0.1"), rounding=ROUND_HALF_UP)
possible_printed_B_denominators = [j for j in range(p, n + 1) if roundpct(p, j) == D(x["baseline_B_printed_percent"])]
assert sum(y["stage_group_counts"]) == y["n"]
r = {
    "tian": {
        "baseline_n": n, "survival_table_n": s, "max_removed_for_subset_comparison": max_removed,
        "min_retained_B_positive_conditional": min_retained_positive,
        "printed_survival_B_positive": observed, "min_minus_printed": min_retained_positive - observed,
        "max_retained_B_non_positive_conditional": max_retained_non_positive,
        "baseline_B_percentage_compatible_denominator_at_one_decimal_within_n": possible_printed_B_denominators,
        "true_age_range_printed_years": x["adult_ages_actual_years"],
        "age_parenthetical_values_with_range_label_years": x["age_parentheses_values_years"],
        "dlbcl_baseline_total": x["baseline_dlbcl_count"], "dlbcl_survival_total": x["survival_dlbcl_count"],
    },
    "chen": {"n":y["n"], "followup_n":y["followup_n"], "disease_deaths_per_followup_percentage":str(roundpct(y["disease_death_count"], y["followup_n"]))},
}
print(json.dumps(r, ensure_ascii=False, indent=2))
