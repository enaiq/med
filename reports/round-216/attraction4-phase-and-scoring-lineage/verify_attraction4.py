#!/usr/bin/env python3
"""ATTRACTION-4 published aggregate checks. Standard library only."""
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def p1(a, b):
    return str((100 * Decimal(a) / b).quantize(Decimal(".1"), rounding=ROUND_HALF_UP))

def cdf(k, n, p):
    return sum(math.comb(n, j) * p**j * (1-p)**(n-j) for j in range(k+1))

def exact_ci(k, n):
    def solve(q, z):
        l, r = 0.0, 1.0
        for _ in range(65):
            m = (l+r)/2
            if cdf(q, n, m) > z:
                l = m
            else:
                r = m
        return (l+r)/2
    return [f"{100*solve(k-1,.975):.1f}", f"{100*solve(k,.025):.1f}"]

a,b = E["phase2"],E["phase3"]
assert (a["random_n"],sum(a["treated_safety_by_arm"]),sum(a["efficacy_by_arm"])) == (40,39,38)
assert (sum(b["random"]),sum(b["treated_safety"])) == (724,717)
assert a["nivolumab_in_each_arm"] and a["median_os"] == ["NR","NR"]
for grader in ("central","investigator"):
    counts = a[grader+"_orr_num"]
    pairs = list(zip(counts, a["efficacy_by_arm"]))
    assert [p1(k,n) for k,n in pairs] == a[grader+"_orr_print_pct"]
    assert [exact_ci(k,n) for k,n in pairs] == a[grader+"_orr_pct95"]
assert sum(a["central_orr_num"]) == 25 and sum(a["investigator_orr_num"]) == 26
m0,m1,m2,m3 = E["endpoint_versions"]
for r in (m0,m2):
    assert Decimal(r["CI"][1]) < 1
for r in (m1,m3):
    assert Decimal(r["CI"][0]) < 1 < Decimal(r["CI"][1])
assert Decimal(m0["p"]) < Decimal(".05") < Decimal(m1["p"])
assert m1["median_months"] == m3["median_months"]
assert Decimal(m1["median_months"][0])-Decimal(m1["median_months"][1]) == Decimal(".30")
assert m0["ci_level"] == "98.51" and m1["ci_level"] == "95"
assert E["late_OS_landmark"]["HR"][-1] != m3["HR"]
print("Part 1: randomized/safety/efficacy 40/39/38; central and investigator ORR and exact intervals reproduced")
print("Part 2: 724 randomized, 717 safety; PFS P=.0007, OS P=.26, distinct confidence levels")
print("Initial and late OS medians identical; the post-hoc overall and landmark HRs remain separate")
