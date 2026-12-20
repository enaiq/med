#!/usr/bin/env python3
"""Offline checks against the published aggregate values in evidence.json."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path
import sys

if sys.argv[1:] == ["--stdin"]:
    d = json.load(sys.stdin)
elif not sys.argv[1:]:
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
else:
    raise SystemExit("Usage: python3 reproduce.py [--stdin]")


def rate(a, n):
    return Decimal(a) / Decimal(n) * 100


def round1(x):
    return x.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)


t=d["trial"]
cn=d["transfer_cn"]
ca=d["transfer_ca"]
fa=t["full_randomized_4_arms"]
pr=t["reported_primary_3_arms"]
assert sum(fa) == cn["total_as_printed"] == 1324
assert len(pr) == cn["number_of_arms_in_same_sentence"]
assert sum(pr) == 1171 and fa[:3] == pr and sum(fa)-sum(pr) == fa[-1] == 153
print(f"Overall four-arm enrollment {sum(fa)}; named three-arm set {sum(pr)}; difference {fa[-1]}")
assert cn["prior_OS_STRIDE_vs_S"] == t["first_OS_STRIDE_vs_S"]
m1,m2=[Decimal(str(x)) for x in cn["prior_OS_months_printed"]]
b1,_,b2=[Decimal(str(x)) for x in t["first_OS_months"]]
assert m1-m2 == Decimal("-7.34") and b1-b2 == Decimal("2.66")
assert b1-m1 == Decimal("10.00")
print(f"Chinese printed vs source median-OS gaps: {m1-m2:+.2f} vs {b1-b2:+.2f} months")
x,y=map(lambda j:Decimal(str(j)),cn["update_OS_rate_pct"])
assert (x-y) == Decimal("10.2")
print(f"Five-year proportion in the later update: {x}% vs {y}%; ratio={x/y:.6f}; difference={x-y:.1f} pp")

f=d["response"]["FDA_primary_randomized"]
s=d["response"]["four_year_update_long_survivors"]
assert f["cutoff"] == s["response_cutoff"] == t["primary_cutoff"]
assert s["minimum_months_since_randomization"] == 36
assert [sum(x) for x in zip(s["CR"],s["PR"])] == s["ORR"]
rn=[sum(k) for k in zip(f["CR"],f["PR"])]
p_primary=[rate(k,n) for k,n in zip(rn,f["n"])]
p_lts=[rate(k,n) for k,n in zip(s["ORR"],s["n"])]
assert [float(round1(p)) for p in p_primary] == f["ORR_pct"]
assert [float(round1(p)) for p in p_lts] == ca["ORR_pct"] == s["ORR_pct"]
assert float(round1(rate(s["CR"][0],s["n"][0]))) == ca["STRIDE_CR_pct"]
print(f"Primary randomized ORR: {tuple(rn)} / {tuple(f['n'])} = "
      f"{p_primary[0]:.6f}% vs {p_primary[1]:.6f}%")
print(f"Selected survivors' ORR: {tuple(s['ORR'])} / {tuple(s['n'])} = "
      f"{p_lts[0]:.6f}% vs {p_lts[1]:.6f}%")
print("Selected survivors' STRIDE CR:",f"{s['CR'][0]}/{s['n'][0]} = {rate(s['CR'][0],s['n'][0]):.6f}%")
d_all=p_primary[0]-p_primary[1]
d_surv=p_lts[0]-p_lts[1]
print(f"Unadjusted between-arm ORR gaps, full vs selected: {d_all:.6f} vs {d_surv:.6f} pp")
print(f"Gap difference due to reporting different populations: {d_surv-d_all:.6f} pp "
      "(descriptive; not a causal or patient-linked estimate)")
assert ca["PFS_HR"] == f["PFS_HR"] and ca["PFS_HR_CI95"] == f["PFS_HR_CI95"]
assert ca["PFS_median_months_single_value"] not in f["PFS_median_months"]
print("FDA primary PFS medians vs lone Canadian printed value:",f["PFS_median_months"],ca["PFS_median_months_single_value"])
