#!/usr/bin/env python3
"""Replicate aggregate table and endpoint-version contrasts."""
from decimal import Decimal
import json
from pathlib import Path

d = json.loads(Path(__file__).with_name("addendum-review-values.json").read_text())
k = d["keynote"]
def diff(pair):
    return Decimal(pair[0]) - Decimal(pair[1])

assert sum(k["randomized"]) == 1060
assert list(reversed(k["conference_annotation_pct"])) == k["review_tab1_pct"]
assert k["review_OS_pct"] == k["ia2_OS_pct"]
contrast = [diff(k[n]) for n in ("review_tab1_pct", "conference_annotation_pct", "ema_tab33_pct")]
assert contrast == list(map(Decimal, ("-12.4", "12.4", "8.2")))
assert contrast[1] - contrast[0] == Decimal("24.8")
o = d["outback"]
assert sum(o["table_randomized"]) == 926 and sum(o["full_report_eligible_primary"]) == 919
assert o["review_PFS_pct"] == o["ASCO_2021_PFS_pct"] != o["full_2023_PFS_pct"]
assert o["review_OS_pct"] == o["full_2023_OS_pct"]
print("KEYNOTE-A18 table / conference annotation / EMA PFS contrasts (pp):", *contrast)
print("OUTBACK recent full report PFS vs review PFS:", *o["full_2023_PFS_pct"], "/", *o["review_PFS_pct"])
