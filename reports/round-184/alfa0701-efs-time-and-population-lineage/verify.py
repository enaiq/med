#!/usr/bin/env python3
"""Reproduce ALFA-0701 public aggregate version and safety-denominator checks."""
from decimal import Decimal, ROUND_HALF_UP, getcontext
import json
from pathlib import Path

getcontext().prec = 50
x = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
c = x["two_main_domestic_prints"]
a, b, z = (x[k] for k in ("A12", "A14", "A19"))
d = Decimal

def nsum(xs):
    return sum(xs)

def pp(pair):
    return d(pair[0]) - d(pair[1])

def display_pct(a, n):
    return str((d(a) * 100 / d(n)).quantize(d("0.1"), rounding=ROUND_HALF_UP))

def compatible_n(arm, total):
    rows = z["safety"]
    return [n for n in range(max(r["counts"][arm] for r in rows), total+1)
            if all(display_pct(r["counts"][arm], n) == r["printed_pct"][arm] for r in rows)]

assert nsum(a["randomized"]) == z["body_randomized_total"] == 280
assert nsum(a["efficacy"]) == b["efficacy_total"] == 278
assert nsum(z["mitt"]) == z["abstract_randomized_wording_total"] == 271
assert z["body_randomized_total"] - nsum(z["mitt"]) == z["body_missing_signed_site_copy"] == 9
assert nsum(z["as_treated"]) == nsum(z["treated_by_assignment"]) == 268
assert z["treated_by_assignment"] != z["as_treated"]
assert all(s["citation"] == "A12" for s in c)
assert all(s["horizon_years"] == b["horizon_years"] and s["horizon_years"] != a["horizon_years"] for s in c)
assert all(s["efs_pct"] == a["efs_pct"] and s["efs_p"] == a["efs_p"] for s in c)
assert all(s["median_efs_months"] == b["median_efs_months"] and s["median_efs_p"] == b["efs_p"] for s in c)
assert z["investigator"]["median_efs_months"] != z["blinded"]["median_efs_months"]
candidates = [compatible_n(i, nsum(z["as_treated"])) for i in range(2)]
assert candidates == [[131], [137]]
stats = {}
for r in z["safety"]:
    ns = z["as_treated"]
    std = [display_pct(count, n) for count,n in zip(r["counts"], ns)]
    wrong = [display_pct(count,n) for count,n in zip(r["counts"], z["treated_by_assignment"])]
    assert std == r["printed_pct"]
    stats[r["event"]] = {"as_treated_published_and_reproduced": std, "by_assignment_diagnostic_only": wrong}
assert pp(a["efs_pct"]) == d("23.7") and pp(b["efs_pct"]) == d("12")
print(json.dumps({
 "direction": "comparison arm then control arm",
 "two_domestic_prints": {
  "label_years": [s["horizon_years"] for s in c],
  "A12_original_horizon_years": a["horizon_years"],
  "early_EFS_pct_pair_and_p_exact_matches": [True, True],
  "A14_p_and_medians_exact_matches": [True, True]
 },
 "early_EFS_published_percentage_difference_pp": str(pp(a["efs_pct"])),
 "conference_three_year_EFS_difference_pp": str(pp(b["efs_pct"])),
 "difference_between_published_pp_differences": str(pp(a["efs_pct"]) - pp(b["efs_pct"])),
 "populations": {
  "randomized_2012": a["randomized"],"analysis_2012":a["efficacy"],
  "mitt_2019":z["mitt"],"treated_by_randomized_arm_2019":z["treated_by_assignment"],"as_treated_2019":z["as_treated"]
 },
 "positive_control_safety_common_denominators_each_arm": candidates,
 "safety_printed_rates_positive_controls":stats
}, indent=2, ensure_ascii=False))
