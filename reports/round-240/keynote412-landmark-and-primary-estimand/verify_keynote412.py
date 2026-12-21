#!/usr/bin/env python3
"""Check the explicitly published KEYNOTE-412 aggregate fields."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

d = (INPUT if "INPUT" in globals() else
     json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
f, later = d["first_analysis"], d["long_analysis"]
DecimalHR = tuple(map(Decimal, f["efs_ci95"]))
assert DecimalHR[0] < 1 < DecimalHR[1]
raw_p, shown, boundary = map(Decimal, (f["efs_meeting_p"], f["efs_journal_display_p"],
                                     f["threshold_journal_display"]))
assert raw_p.quantize(Decimal(".001"), rounding=ROUND_HALF_UP) == shown
assert raw_p > boundary
t, c = map(Decimal, f["efs_24_month_rate_pct"])
assert t-c == Decimal("7.0")
assert sum(f["randomized"]) == 804 and sum(later["cps_ge_1_n"]) == 685
assert later["all_randomized_efs_hr"] != later["cps_ge_1_efs_hr"]
print("Early randomized N:", sum(f["randomized"]))
print("24-month descriptive difference:", t-c, "percentage points")
print("Primary time-to-event P displays:", raw_p, "->", shown, "; boundary:", boundary)
print("Later all-randomized / CPS>=1 HR:", later["all_randomized_efs_hr"], later["cps_ge_1_efs_hr"])
