#!/usr/bin/env python3
"""Cross-check published ABC-06 group-level fields and precision."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

d = (INPUT if "INPUT" in globals() else
     json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
t, r = d["published_trial"], d["review_table3"]
c, hypo = d["chinese_consensus_appendix6"], d["meeting_2019"]
assert d["adult_eligibility_lower_age_years"] >= 18
assert sum(d["randomized_n"]) == 162
assert t["os_median_months"] == r["os_median_months"]
assert t["os_adjusted_hr"] == r["os_hr"] == hypo["observed_os_hr"]
assert t["os_p"] == r["os_p"]
assert t["radiological_pfs_median_months"][0] == r["pfs_median_months"][0]
assert r["pfs_hr"] == hypo["power_target_os_hr"]
assert t["pfs_two_arm_hr"] is t["pfs_two_arm_p"] is None
assert t["radiological_pfs_median_months"][1] is t["response_num"][1] is None
orr = Decimal(100)*t["response_num"][0]/t["response_denom"][0]
assert orr.quantize(Decimal("1"), rounding=ROUND_HALF_UP) == Decimal(t["orr_pct_printed"][0])
assert t["icc"]["n"] == [34,38]
assert c["icc_treated_median"] == t["icc"]["exploratory_median_pfs"][0]
assert c["icc_treated_interval95"] == t["icc"]["pfs_ci95"]
print(f"N={sum(d['randomized_n'])}; combination radiological ORR 4/81={orr:.6f}%")
print("Reported ABC-06 comparator imaging PFS, between-arm imaging PFS HR/P, comparator ORR:", [None]*4)
print("ICC observed-arm comparison:", c["printed_label"], "vs PFS", c["icc_treated_median"], c["icc_treated_interval95"])
print("Shared design-PFS display value tracked as different roles:", hypo["power_target_os_hr"])
