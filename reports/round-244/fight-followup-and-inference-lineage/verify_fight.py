"""Reproduce FIGHT public group arithmetic and version comparisons."""
import json
from decimal import Decimal as D
from pathlib import Path

if "INPUT" not in globals():
    INPUT = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
f = INPUT["published_fields"]
c, h, early, final = (f[k] for k in ("chinese_journal", "huaxi_followup", "early", "final"))
assert c["actual_reference"] == "LANCET_INITIAL"
assert h["cutoff"] == early["cutoff"] and early["cutoff"] < final["cutoff"]
assert h["median_months"] == early["median_followup_months"] == "10.9"
lo, hi = map(D, h["printed_interval"])
assert D(h["median_months"]) > hi >= lo
a, b = map(D, early["iqr_months"])
assert a < D(early["median_followup_months"]) < b

assert early["n"] == final["n"] == [77, 78]
assert sum(final["n"]) == 155 and sum(final["safety_n"]) == 153
assert c["pfs_median_months"] == early["pfs_median_months"] == final["pfs_median_months"]
assert c["os_median_months"] == final["os_median_months"] != early["os_median_months"]
assert D(early["pfs_p"]) == D("0.073") < D(early["sponsor_stated_two_sided_alpha"]) == D("0.20")
assert final["formal_hypothesis_testing"] is False
for key in ("pfs_hr_ci95", "os_hr_ci95"):
    lo, hi = map(D, final[key])
    assert lo < D(1) < hi

print("Initial: median follow-up 10.9 outside Huaxi 0.03–0.22, inside published IQR 6.3–14.2.")
print("Early PFS P=0.073 < sponsor-stated two-sided alpha=0.20.")
print("Final OS 19.2/13.5 matches Chinese numbers; final nominal PFS and OS HR intervals include 1.")
print("FIGHT: randomized ITT 77+78=155; safety 76+77=153.")
