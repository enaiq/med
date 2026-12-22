#!/usr/bin/env python3
"""Verify printed cohort/endpoint arithmetic and the conditional Greenwood bound."""
from pathlib import Path
from math import sqrt
from statistics import NormalDist
import json

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
cohort = x["cohort_flow"]
assert cohort["identified"] - cohort["excluded"] == cohort["analysis"]
h = x["sequential_histology"]
n = h["n"]
assert h["DLBCL"] + h["other_high_grade_B_cell_label"] == n
p = h["sft_three_year"]["estimate_pct"] / 100
l, u = [v / 100 for v in h["sft_three_year"]["ci95_pct"]]
eps = 0.5 * 10 ** (-h["sft_three_year"]["printed_pct_decimals"]) / 100
z = NormalDist().inv_cdf(0.975)

# If r <= n * S_before, Greenwood d/[r(r-d)] in an event
# contributes at least (1/S_after - 1/S_before)/n.
# Summing and multiplying by S_final**2 gives Var(S) >= S*(1-S)/n.
def sd_floor(s):
    return sqrt(s * (1 - s) / n)

floor_nominal = sd_floor(p)
floor_with_display = min(sd_floor(p - eps), sd_floor(p + eps))
printed_se_nominal = (u - l) / (2 * z)
printed_se_max_with_display = ((u + eps) - (l - eps)) / (2 * z)
assert printed_se_max_with_display < floor_with_display
age = x["age_locations"]
assert age["prose_range"][0] >= 18 and age["table1_range"][0] >= 18
assert age["prose_range"][1] == age["table1_range"][1]
assert age["prose_range"][0] != age["table1_range"][0]
print(json.dumps({"doi": x["doi"], "n_with_sequential_transformation": n,
                  "three_year_SFT_printed": {"point": p, "CI95": [l, u]},
                  "minimum_Greenwood_SE_no_left_truncation": floor_nominal,
                  "minimum_Greenwood_SE_even_with_display_rounding": floor_with_display,
                  "SE_implied_if_plain_normal_CI": printed_se_nominal,
                  "maximum_CI_implied_SE_even_with_display_rounding": printed_se_max_with_display,
                  "age_printed_locations": age, "five_year_printed_labels": x["five_year"]},
                  sort_keys=True, ensure_ascii=False, indent=2))
