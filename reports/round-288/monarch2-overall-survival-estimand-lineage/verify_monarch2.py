#!/usr/bin/env python3
"""Check source labels, printed precision, and published population counts."""
import json
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

r = e["records"]
c, a, f, z = (r[k] for k in ("cn", "author_interim", "fda_interim", "author_final"))
d = lambda x: Decimal(str(x))
assert e["trial"]["registry_id"] == a["registry_id"] == "NCT02107703"
assert sum(e["trial"]["randomized_arm_counts"]) == e["trial"]["total_randomized"] == 669
assert c["printed_os_statistic"] == "平均OS" and a["os_statistic"] == "median"
assert c["printed_os_group_months"] == a["os_medians_months"] == f["os_medians_months"] == [46.7, 37.3]
assert d(a["os_medians_months"][0]) - d(a["os_medians_months"][1]) == d(c["printed_os_increase_months"]) == Decimal("9.4")
assert a["os_ci95"] == c["printed_os_ci95"]
assert d(a["os_hr"]).quantize(Decimal("0.01"), ROUND_HALF_UP) == d(c["printed_os_hr"])
assert d(f["p_full_precision"]).quantize(Decimal("0.01"), ROUND_HALF_UP) == d(a["os_p_print"]) == d(c["printed_os_p"])
assert z["os_medians_months"] == [45.8, 37.3] and sum(z["os_events_by_group"]) == z["os_events"] == 440
print("MONARCH 2: 46.7 - 37.3 = 9.4-month difference between published medians; Chinese prose says mean.")
print("Final version 45.8/37.3 months is recorded separately.")
