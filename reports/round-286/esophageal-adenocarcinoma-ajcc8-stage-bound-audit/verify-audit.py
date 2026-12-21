#!/usr/bin/env python3
"""Recompute three published aggregate bounds; stdlib only, no external access."""
import json
from math import sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
a, e, o = (d["rows"][key] for key in ("all", "EGJ", "other_esophagus"))
assert all(a[k] == e[k] + o[k] for k in a)
assert sum(d["cohort"]["non_EGJ_esophageal_location_counts"].values()) == o["n"]
results = {}
for key, row in d["rows"].items():
    n, n0, n1, t1 = (row[k] for k in ("n", "pN0", "pN1", "pT1"))
    assert n0 + n1 <= n and t1 <= n
    assert sum(row[k] for k in ("pStage_I", "pStage_II", "pStage_III", "pStage_IVA")) == n
    ii_upper = n0 + min(t1, n1)
    early = row["pStage_I"] + row["pStage_II"]
    results[key] = {
        "I_plus_II_printed": early,
        "I_plus_II_conditional_upper": ii_upper,
        "I_plus_II_printed_minus_upper": early - ii_upper,
        "II_alone_printed": row["pStage_II"],
        "II_alone_conditional_upper": ii_upper,
        "II_conditional_upper_if_stage_I_is_fixed": ii_upper - row["pStage_I"],
    }
age = d["age_other_esophagus"]
half = 0.5 * 10 ** (-age["display_places"])
min_display_mean = float(age["printed_mean_years"]) - half
max_display_sd = float(age["printed_SD_years"]) + half
min_bound = min_display_mean - sqrt(o["n"] - 1) * max_display_sd
assert min_bound > 18
assert [x["I_plus_II_printed_minus_upper"] for x in results.values()] == [16, 17, -1]
result = {
    "invariant": "Under the printed AJCC v8 pathologic adenocarcinoma stage and same-participant assumptions, stages I and II are a subset of N0 union (T1 intersection N1).",
    "all_printed_stage_counts_sum_to_column_n": True,
    "all_selected_margins_add_across_unmatched_subgroups": True,
    "rows": results,
    "age_lower_bound_only_other_esophagus": {
        "n": o["n"], "mean_conservative_low_years": round(min_display_mean, 8),
        "population_SD_conservative_high_years": round(max_display_sd, 8),
        "age_conservative_low_years": round(min_bound, 8),
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2))
