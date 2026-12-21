#!/usr/bin/env python3
"""Verify published RATIONALE-301 adult aggregate counts and display precision."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

doc = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a = doc["numeric"]
main, sub, sf, subsf = (a[k] for k in ("global_itt", "china_itt", "global_safety", "china_subgroup_safety"))


def pct(k, n):
    return Decimal(100)*Decimal(k)/Decimal(n)


def display(k, n):
    return pct(k, n).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)


def check_counts(k, n, rates):
    assert [display(x, y) for x, y in zip(k, n)] == [Decimal(str(x)) for x in rates]
    return [f"{x}/{y}={pct(x,y):.6f}%" for x, y in zip(k, n)]


assert sum(main["n_randomized"]) == main["n_total"] == 674
assert main["planned"] == [1, 1] and a["printed_cn_ratio"] == [2, 1]
print(f"Randomized arm shares: {pct(342,674):.6f}% / {pct(332,674):.6f}%")
assert sum(sub["n_randomized"]) == sub["n_total"] == 425 < 674
assert [x-y for x,y in zip(main["n_randomized"],sf["n"])] == [4, 8]
for k in ("at_least_3_all", "at_least_3_related"):
    print(k, *check_counts(sf[k], sf["n"], sf[k+"_pct"]))
assert all(x <= y for x,y in zip(sf["at_least_3_related"], sf["at_least_3_all"]))
candidate_n = []
for count, rate, cap in zip(subsf["at_least_3_related"], subsf["at_least_3_related_pct"],
                            sub["n_randomized"]):
    one = [n for n in range(count, cap+1) if display(count, n) == Decimal(str(rate))]
    candidate_n.append(one)
assert candidate_n == [[213], [205]]
assert [one[0] for one in candidate_n] == subsf["derived_n_condition"]
other = [display(k, n) for k,n in zip(subsf["at_least_3_related"], sub["n_randomized"])]
assert other == [Decimal("24.7"), Decimal("53.3")]
print("China conditional safe denominators:", candidate_n, "; use randomized instead:", *other)
print("Global ORR", *check_counts(main["orr_counts"],main["n_randomized"],main["orr_report_pct"]))
v = a["efficacy_versions"]
assert v["lba2_global_pfs"] == v["jama_global_pfs"] != v["lba36_global_pfs"]
assert v["lba2_china_pfs"] != v["lba2_global_pfs"]
changes = [Decimal(str(x))-Decimal(str(y)) for x,y in zip(v["lba36_global_pfs"], v["jama_global_pfs"])]
assert changes == [Decimal("0.1"), Decimal("0.2")]
print("Earlier vs later global median PFS (month):", *changes)
os = a["os"]
assert os["hr_ci_precise"][-1] < os["noninferiority_upper_margin"]
assert os["superiority_p_observed"] > os["superiority_p_boundary"]
print("OS criteria:", os["hr_ci_precise"][-1], "<", os["noninferiority_upper_margin"],
      ";", os["superiority_p_observed"], ">", os["superiority_p_boundary"])
print("PASS")
