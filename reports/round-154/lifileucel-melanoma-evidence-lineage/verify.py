#!/usr/bin/env python3
"""Recheck only published group-count arithmetic; no network or individual data."""
import json
import sys
from decimal import Decimal, ROUND_HALF_UP
from math import comb
from pathlib import Path

source = sys.stdin if "--stdin" in sys.argv else Path(__file__).with_name("evidence.json").open(encoding="utf-8")
with source:
    v = json.load(source)

def pct(k, n):
    return Decimal(100) * Decimal(k) / Decimal(n)

def display1(x):
    return x.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)

def inverse_increasing(f, target):
    lo, hi = 0.0, 1.0
    for _ in range(75):
        mid = (lo + hi) / 2
        if f(mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def upper_tail(k, n, p):
    return sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n+1))

def cp(k, n):
    a = 0 if k == 0 else inverse_increasing(lambda p: upper_tail(k, n, p), 0.025)
    b = 1 if k == n else inverse_increasing(lambda p: upper_tail(k+1, n, p), 0.975)
    return a, b

def confirm(label, k, n, printed, expected_ci=None):
    p = pct(k, n)
    assert display1(p) == Decimal(str(printed)), label
    msg = f"{label}: {k}/{n} = {p:.6f}%"
    if expected_ci is not None:
        ci = tuple(round(x*100, 1) for x in cp(k,n))
        assert ci == tuple(expected_ci), (label, ci)
        msg += f"; exact 95% CI {ci[0]:.1f}% to {ci[1]:.1f}%"
    print(msg)

d = v["C144_01"]
a, f, y = d["pooled_2022"], d["FDA_2024_approval_basis"], d["JCO_5year"]
assert a["enrolled_2_plus_4"] > a["safety"] > a["fas"]
assert sum(f["safety_all"]) == a["safety"] == 156
assert a["cohort2_fas"] + a["cohort4_fas"] == a["fas"] == 153
assert sum(a["response_breakdown"].values()) == sum((y["cr"],y["pr"])) == y["orr"][0] == 48
assert sum(f[x] for x in ("cr", "pr")) == f["phase2_cohort4_orr"][0]
confirm("ORR 2022, combined analysis", *a["orr"]["pooled"], 31.4, [24.1, 39.4])
confirm("ORR 2022, cohort 2", *a["orr"]["cohort2"], 34.8, [23.5, 47.6])
confirm("ORR 2022, cohort 4", *a["orr"]["cohort4"], 28.7, [19.5, 39.4])
confirm("ORR FDA, cohort 4 selected set", *f["phase2_cohort4_orr"], 31.5, [21.1, 43.4])
confirm("2025 complete response", y["cr"], y["n"], 5.9)
confirm("2025 partial response", y["pr"], y["n"], 25.5)

assert a["prior_pd1_or_pdl1"] == a["fas"]
confirm("Ever prior CTLA-4 plus overlapping prior PD-1/L1 history", a["prior_ctla4"], a["fas"], 81.7)
confirm("Prior combination treatment", a["prior_joint_pd1_ctla4"], a["fas"], 53.6)
assert a["prior_ctla4"] - a["prior_joint_pd1_ctla4"] == 43
print(f"Distinct prior-exposure labels: 43/{a['fas']} = {pct(43, a['fas']):.6f} pp difference")

confirm("Any target-lesion SOD decrease 2022", *a["target_lesion_sod_reduction"], 78.6)
confirm("Any target-lesion SOD decrease 2025", *y["target_lesion_sod_reduction"], 79.3)
assert y["n"] - y["target_lesion_sod_reduction"][1] == 13
confirm("Ongoing response at five-year assessment among original responders", *y["reported_ongoing_at_5year_assessment"], 31.3)
confirm("FDA prolonged or unresolved grade >=3 cytopenia", *f["persistent_grade_ge3_cytopenia"], 45.5)
assert sum(v["M14TIL"]["itt"]) == 168
assert y["median_os_followup_months"] == 57.8
assert y["all_complete_5year_followup"] == 28
print("All aggregate checks passed.")
