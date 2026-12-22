#!/usr/bin/env python3
"""Audit the aggregate endpoint mapping and conditional C-index bounds."""
from pathlib import Path
from math import sqrt
import json
data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
m = data["main"]
cross = m["endpoint_crosscheck"]
p, t = cross["prose_section_3_5"], cross["table_3_current_study"]
roles = ("OS", "PFS")
groups = cross["order_as_context_and_reindexed_table"]
assert cross["time_years"] == 4 and groups == ["high", "low"]
assert m["cohort"]["published_age_range_years"][0] < 18
assert data["age_scope_control"]["age_range_years"][0] >= 18
rows = []
for i, group in enumerate(groups):
    for ep, other in zip(roles, reversed(roles)):
        rows.append({"group": group, "endpoint": ep, "prose": p[ep][i],
                     "table_same_endpoint": t[ep][i], "table_other_endpoint": t[other][i],
                     "same_endpoint_match": p[ep][i] == t[ep][i],
                     "other_endpoint_match": p[ep][i] == t[other][i]})
assert sum(x["other_endpoint_match"] for x in rows) == 4
assert sum(x["same_endpoint_match"] for x in rows) == 0
ext = m["separate_external"]
width = max(ext["C_index_original_scale"]) - min(ext["C_index_original_scale"])
# Bounded observations have population variance <= width**2 / 4.
# For a sample of m>=2 values: m/(m-1)<=2 and s/sqrt(m)<=width/2.
sd_cap, se_cap = width * sqrt(0.5), width / 2
scales = {}
for role, v in ext["entries"].items():
    scales[role] = {**v, "ordinary_sample_SD_max_m_at_least_2": sd_cap,
                    "ordinary_SE_from_sample_SD_max_m_at_least_2": se_cap,
                    "plusminus_over_both": v["plusminus"] > max(sd_cap, se_cap)}
assert all(x["plusminus_over_both"] for x in scales.values())
print(json.dumps({"doi": m["doi"], "comparison_model":cross["model"],
                  "comparison_time_years": cross["time_years"], "main_cohort_n":m["cohort"]["published_n"],
                  "endpoint_compare":rows, "separate_external_model":ext["model"],
                  "separate_external_age_minimum_established":False,
                  "separate_external_cohort_n":ext["published_n"], "conditional_plusminus_check":scales,
                  "independent_adult_control_n":data["age_scope_control"]["published_n"]},
                  ensure_ascii=False, sort_keys=True, indent=2))
