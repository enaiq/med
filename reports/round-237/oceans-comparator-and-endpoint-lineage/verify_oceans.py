#!/usr/bin/env python3
"""Recompute printed OCEANS aggregate checks from evidence.json."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

d = (INPUT if "INPUT" in globals() else
     json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
a = d["comparison"]
pairs = list(zip(a["arms_in_cn"], a["arms_in_cited_author_abstract"]))
assert len(pairs) == len(d["arm_order"]) == 2
missing_by_arm = []
for cn, ref in pairs:
    missing = set(ref) - set(cn)
    assert not (set(cn) - set(ref))
    assert missing == {"吉西他滨"}
    missing_by_arm.append(sorted(missing))
assert set(pairs[0][1]) & set(pairs[1][1]) == {"吉西他滨", "卡铂"}
total = sum(a["randomized_by_arm"])
p = Decimal(100) * a["final_os_deaths_n"] / total
assert total == a["randomized_total"] == 484
reg = d["source"]["regulator_2017"]
assert reg["table14_arm_n"] == a["randomized_by_arm"]
assert reg["table14_median_pfs_months"] == a["primary_pfs_median_months"]
assert reg["age_range_years"][0] >= 18
assert p.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP) == Decimal(a["final_os_deaths_pct_1dp"])
assert Decimal(a["primary_pfs_p_upper_original"]) < Decimal(a["primary_pfs_p_upper_cn"])

def difference(key):
    t, c = map(Decimal, a[key])
    return t-c

assert difference("primary_pfs_median_months") == Decimal("4.0")
assert difference("final_os_median_months") == Decimal("0.7")
assert difference("formal_2011_earlier_os_median_months") == Decimal("5.6")
print("arm label missing:", missing_by_arm)
print(f"randomized=242+242={total}; final OS deaths={p:.8f}%")
print("median differences, months (primary PFS, final OS, earlier OS):",
      *(difference(k) for k in ("primary_pfs_median_months", "final_os_median_months",
                                "formal_2011_earlier_os_median_months")))
print("2012 PFS P threshold implication verified")
