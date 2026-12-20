#!/usr/bin/env python3
"""Reproduce published aggregate complements and percentage-point contrasts offline."""
import json
from fractions import Fraction
from pathlib import Path

x = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
z = x["china"]
e = x["c07"]["early_reported_at_analysis"]
l = x["c07"]["late_os_update"]
m = x["mosaic"]
g = m["conference_four_year_DFS"]
s = m["six_year_OS"]
t = m["ten_year_OS"]
F = Fraction

def pct_complement(hr):
    return str(100 * (1 - F(hr)))

def pp(values):
    return format(float(F(values[0]) - F(values[1])), ".1f")

cp = F(e["p_exact"])
fits = [cp < F(a) for a in z["p_upper_limits"]]
negative_p_matches = [
    F(p) < F(z["p_upper_limits"][0]) for p in
    (l["age_lt70_os_p"], s["stage_III"]["p"], t["stage_III"]["p"])
]
reductions = [
    pct_complement(e["dfs_hr"][0]), pct_complement(l["dfs_hr"][0]),
    pct_complement(l["os_hr"][0]), pct_complement(l["age_lt70_os_hr"][0]),
    pct_complement(s["stage_III"]["hr"]), pct_complement(t["stage_III"]["hr"])
]
difference_pp = {
    "C07_early_DFS_3y": pp(e["three_year_dfs_pct"]),
    "MOSAIC_first_DFS_3y_overall": pp(m["earliest"]["three_year_DFS_pct"]),
    "MOSAIC_2005_DFS_4y_stage_II": pp(g["stage_II"]),
    "MOSAIC_2005_DFS_4y_stage_III": pp(g["stage_III"]),
    "MOSAIC_2009_OS_6y_overall": pp(s["overall"]["pct"]),
    "MOSAIC_2009_OS_6y_stage_III": pp(s["stage_III"]["pct"]),
    "MOSAIC_2015_OS_10y_overall": pp(t["overall"]["pct"]),
    "MOSAIC_2015_OS_10y_stage_II": pp(t["stage_II"]["pct"]),
    "MOSAIC_2015_OS_10y_stage_III": pp(t["stage_III"]["pct"]),
}
assert z["mosaic_followed_by_4year_dfs"] == g["stage_III"]
assert z["mosaic_followed_by_4year_dfs"] != g["stage_II"]
assert z["c07_first_3year_dfs"] == e["three_year_dfs_pct"]
assert sum(m["randomized"]) == z["mosaic_reported_enrolled"] == 2246
assert z["c07_reported_enrolled"] == e["eligible_with_followup"] == 2407
assert e["stated_registered"] - e["eligible_with_followup"] == 85
assert l["eligible_with_followup"] - e["eligible_with_followup"] == 2
assert z["two_reported_reductions_percent"] == [int(reductions[0])] * 2
assert z["attached_endpoint"] == ["death", "death"]
assert fits == [True, True]
assert negative_p_matches == [False, False, False]
assert reductions == ["20", "18", "12", "20", "20", "20"]
assert list(difference_pp.values()) == ["4.3", "5.3", "3.8", "8.7", "2.5", "4.2", "4.6", "-1.1", "8.1"]
print(json.dumps({
    "arm_order": "comparison then control; every pair from its own publication/group",
    "c07_first_selected_total": e["eligible_with_followup"],
    "c07_registered_minus_first_selected": e["stated_registered"] - e["eligible_with_followup"],
    "c07_update_minus_first_selected": l["eligible_with_followup"] - e["eligible_with_followup"],
    "mosaic_randomized_total": sum(m["randomized"]),
    "cn23_dfs_4y_pair_exact_match_M05_stage_III": True,
    "cn23_dfs_4y_pair_exact_match_M05_stage_II": False,
    "cn23_two_hazard_complement_matches_C07_early_DFS": [True, True],
    "C07_early_DFS_p_below_both_cn23_thresholds": fits,
    "OS_p_below_cn23_threshold_comparators": dict(zip(
        ("C07_lt70", "MOSAIC_2009_stage_III", "MOSAIC_2015_stage_III"), negative_p_matches)),
    "relative_hazard_complement_percent": dict(zip(
        ("C07_first_DFS", "C07_update_DFS", "C07_update_OS", "C07_lt70_OS",
         "MOSAIC_2009_stage_III_OS", "MOSAIC_2015_stage_III_OS"), reductions)),
    "published_percentages_difference_pp": difference_pp,
}, indent=2, ensure_ascii=False))
