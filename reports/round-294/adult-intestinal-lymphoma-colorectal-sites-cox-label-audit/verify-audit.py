#!/usr/bin/env python3
"""Reproduce threshold, display precision and published marginal count checks."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
alpha = Decimal(d["method_alpha"])
half_bin = Decimal("0.5") * Decimal(10) ** (-d["p_digits"])
p_rows = {}
for family, row in d["published_location_p"].items():
    p_rows[family] = {}
    for endpoint, printed in row.items():
        p = Decimal(printed)
        low, high = p - half_bin, p + half_bin
        p_rows[family][endpoint] = {
            "printed_p": printed,
            "nearest_rounding_bin": [str(low), str(high)],
            "lower_bin_ge_alpha": low >= alpha,
            "upper_bin_lt_alpha": high < alpha,
            "printed_p_lt_alpha": p < alpha,
        }
dlbcl = d["all_intestinal_dlbcl_count"]
n = d["cohort"]["n"]
percentage = (Decimal(100) * dlbcl["total"] / n).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
print(json.dumps({
    "cohort_n": n,
    "site_counts_sum": sum(d["site_counts"].values()),
    "all_histology_colon_plus_rectum": d["site_counts"]["colon"] + d["site_counts"]["rectum"],
    "total_intestinal_dlbcl_count_from_sex_rows": dlbcl["male"] + dlbcl["female"],
    "total_intestinal_dlbcl_percent_recomputed": str(percentage),
    "site_p_comparisons": p_rows,
}, ensure_ascii=False, indent=2, sort_keys=True))
