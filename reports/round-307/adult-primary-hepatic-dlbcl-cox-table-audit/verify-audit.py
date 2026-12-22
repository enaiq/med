#!/usr/bin/env python3
"""Recompute printed aggregate Cox table fields under ordinary Wald assumptions."""
from pathlib import Path
from math import erfc, exp, sqrt
from statistics import NormalDist
import json

source = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
cohort = source["cohort"]
table = source["table_2"]
assert sum(cohort["histology_counts"].values()) == cohort["size"] == table["printed_table_n"]
assert cohort["group_age_years"][0] >= 18
b_half = 0.5 * 10 ** -table["coefficient_decimal_places"]
se_half = 0.5 * 10 ** -table["se_decimal_places"]
w_half = 0.5 * 10 ** -table["wald_decimal_places"]
q = NormalDist().inv_cdf(0.975)
rows = []
for key, b, se, w, p, hr, lo, hi in table["rows"]:
    z = b / se
    min_w = ((b - b_half) / (se + se_half)) ** 2
    max_w = ((b + b_half) / (se - se_half)) ** 2
    separation = max_w < w - w_half or min_w > w + w_half
    assert b > b_half and se > se_half and separation, key
    rows.append({
        "role": key, "printed": {"B": b, "SE": se, "Wald_chi_square": w, "P": p, "HR": hr, "CI95": [lo, hi]},
        "ordinary_same_coefficient": {
            "Wald_chi_square": z ** 2,
            "Wald_chi_square_full_open_rounding_bounds_enclosed": [min_w, max_w],
            "published_Wald_rounding_separate": separation,
            "two_sided_P": erfc(abs(z) / sqrt(2)),
            "log_Wald_CI95": [exp(b - q * se), exp(b + q * se)],
        },
        "printed_Wald_chi_square_tail_if_df1": erfc(sqrt(w / 2)),
        "printed_Wald_chi_square_tail_if_df2": exp(-w / 2),
    })
assert round(rows[-1]["ordinary_same_coefficient"]["Wald_chi_square"], 6) == 3.514762
assert round(rows[-1]["ordinary_same_coefficient"]["two_sided_P"], 6) == 0.060824
assert round(rows[-1]["printed_Wald_chi_square_tail_if_df1"], 6) == 0.005964
out = {
    "article_id": source["publication"]["article_id"],
    "group_count": cohort["size"],
    "DLBCL_composition_fraction": cohort["histology_counts"]["DLBCL"] / cohort["size"],
    "rows": rows,
}
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
