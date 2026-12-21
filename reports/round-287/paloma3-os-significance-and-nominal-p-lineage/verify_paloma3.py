#!/usr/bin/env python3
"""Verify printed estimates and version labels, without re-estimating survival."""
import json
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s = e["sources"]
c20, a18, c24, a21, fda = (s[k] for k in ("cn_2020", "author_2018", "cn_2024", "author_2021", "official_fda"))
assert c20["os_reference_identity"] == c24["reference_53_identity"] == a18["doi"]
assert c24["reference_54_identity"] == a21["doi"]
assert e["trial"]["registry_id"] == a18["registry_id"] == a21["registry_id"] == fda["registry_id"]
assert sum(e["trial"]["randomized_arms"]) == e["trial"]["randomized_total"] == 521
assert c20["os_medians_months"] == a18["os_medians_months"] == fda["os_medians_months"] == [34.9, 28.0]
assert 0.05 < a18["os_two_sided_p"] == 0.09 and a18["os_hr_ci95"][0] < 1 < a18["os_hr_ci95"][1]
assert Decimal(str(fda["os_printed_p"])).quantize(Decimal("0.01"), ROUND_HALF_UP) == Decimal("0.09")
assert c24["os_medians_months"] == a21["os_medians_months"] == [34.8, 28.0]
assert Decimal(str(a21["os_hr"])).quantize(Decimal("0.01"), ROUND_HALF_UP) == Decimal(str(c24["os_hr"]))
assert c24["os_printed_p"] == 0.22 and a21["os_nominal_one_sided_p"] == 0.0221
print("2018 prespecified two-sided P=.09; 2024 prints .22 beside the updated 34.8/28.0-month estimate.")
print("The separately cited 2021 ASCO update prints one-sided nominal P=.0221.")
