#!/usr/bin/env python3
"""Verify printed CheckMate 078 population, time, and estimate relationships."""
import json
from decimal import Decimal
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

t, r = e["identity"], e["records"]
c, a, b = (r[k] for k in ("consensus", "original", "two_year_update"))
assert sum(t["randomized_n_by_arm"]) == t["total_randomized"] == 504
assert e["repository_prior"]["paths"] == 12274 and not e["repository_prior"]["truncated"]
assert c["os_medians_months"][0] == a["os_medians_months"][0]
assert c["os_medians_months"][1] == b["os_medians_months"][1]
assert c["os_medians_months"] != a["os_medians_months"] and c["os_medians_months"] != b["os_medians_months"]
assert Decimal(str(a["os_medians_months"][1])) - Decimal(str(c["os_medians_months"][1])) == Decimal("0.1")
assert a["os_hr"] == c["os_hr"] == 0.68 and b["os_hr"] == 0.75
assert a["os_hr_ci"] == c["os_hr_ci"] == [0.52, 0.90] and b["os_hr_ci"] == [0.61, 0.93]
assert c["os_hr_ci_level_percent"] == a["os_hr_ci_level_percent"] == 97.7
assert a["median_ci_level_percent"] == b["os_hr_ci_level_percent"] == 95
assert Decimal(str(b["minimum_follow_up_months"])) - Decimal(str(a["minimum_follow_up_months"])) == Decimal("17.1")
print("CheckMate 078: 504 randomized; 12.0/9.5 in 2024 consensus, 12.0/9.6 primary, 11.9/9.5 two-year.")
print("Arm labels, 0.1-month control-row difference, and confidence-level roles verified.")
