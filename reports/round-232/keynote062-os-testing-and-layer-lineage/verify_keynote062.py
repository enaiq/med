#!/usr/bin/env python3
"""KEYNOTE-062: checks of public aggregate endpoint and comparison labels."""
from decimal import Decimal
import json
from pathlib import Path

e = globals().get("INPUT")
if e is None:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
t = e["trial"]
whole, high = t["n_cps_ge_1"], t["n_cps_ge_10"]
assert sum(whole) == 763 and sum(high) == 281
assert all(x < y for x, y in zip(high, whole))
print(f"CPS>=1 total {sum(whole)}; CPS>=10 total {sum(high)}; P+C/P/C ordering normalized to P/P+C/C")
orig, cn20, cn25 = t["mono_os"][1], t["cn2020"], t["cn2025"]
assert orig["months"] == cn20["months"]
assert cn25["months"][0] == orig["months"][0]
assert cn25["months"][1] == t["mono_os"][0]["months"][0] != orig["months"][1]
d = lambda x: Decimal(str(x))
correct = d(orig["months"][0]) - d(orig["months"][1])
printed = d(cn25["months"][0]) - d(cn25["months"][1])
assert correct == d(6.6) and printed == d(6.8)
print(f"CPS>=10 median differences: original {correct}; mixed comparison {printed} months")
noninferiority = t["mono_os"][0]
margin_gap = d(noninferiority["ni_hr_margin"]) - d(noninferiority["ci"][1])
assert noninferiority["confidence"] == .992 and margin_gap == d(.02)
assert orig["ci"][1] < 1 and orig["analysis"].startswith("descriptive")
print(f"NI: upper bound {noninferiority['ci'][1]:.2f} (99.2% CI), margin {noninferiority['ni_hr_margin']:.2f}, gap {margin_gap}")
for r in t["combo_os"] + [t["combo_primary_pfs"]]:
    assert round(r["p_2019"], 2) == r["p_2020"]
print("Published nominal P values match between reporting precisions; no formal test is reconstructed.")
