#!/usr/bin/env python3
"""Verify aggregate spread and subgroup coverage; Python standard library only."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
x, w = d["xu"], d["wang"]
n = D(x["n"])
rlo, rhi = map(D, x["table_range_months"])
half = D("0.5").scaleb(-x["month_print_places"])
spread = rhi - rlo
factor = (n / (n - 1)).sqrt()
upper_rounded = (spread + 2 * half) * factor / 2
minimum_published_sd = D(x["table_and_results_sd_months"]) - half
round_percentage = lambda k, denominator: str((D(k) * 100 / D(denominator)).quantize(D("0.1"), rounding=ROUND_HALF_UP))
grouped = sum(w["explicit_location_count"].values())
assert x["abstract_and_discussion_value_months"] == x["table_and_results_mean_months"]
assert x["abstract_and_discussion_sd_months"] == x["table_and_results_sd_months"]
assert minimum_published_sd - upper_rounded > 5
assert w["age_years"][0] >= 18 and grouped == 13
print(json.dumps({
    "xu_months": {
        "median_label_difference": str(D(x["table_and_results_median_months"]) - D(x["abstract_and_discussion_value_months"])),
        "range_width_as_printed": str(spread),
        "SD_sample_upper_as_printed": str((spread * factor / 2).quantize(D("0.00000001"))),
        "SD_sample_upper_allowing_endpoint_rounding": str(upper_rounded.quantize(D("0.00000001"))),
        "SD_population_upper_allowing_endpoint_rounding": str((spread / 2 + half).quantize(D("0.001"))),
        "published_SD_conservative_low": str(minimum_published_sd),
        "lower_bound_gap_with_rounding": str((minimum_published_sd - upper_rounded).quantize(D("0.00000001"))),
        "survival_printed_count_ratio_check_OS_percent": round_percentage(x["reported_5year_OS_count"], n),
        "survival_printed_count_ratio_check_DFS_percent": round_percentage(x["reported_5year_DFS_count"], n),
    },
    "wang": {
        "upper_middle_lower_sum": grouped,
        "cohort_total_minus_location_sum": w["n"] - grouped,
        "coverage_percent_if_disjoint_and_same_denominator": str(D(grouped) * 100 / D(w["n"])),
        "adjacent_positive_controls_percent": [round_percentage(k, w["n"]) for k in w["aggregate_check_counts"]]
    }
}, ensure_ascii=False, indent=2))
