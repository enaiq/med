#!/usr/bin/env python3
"""Exact interval checks on public DREAMseq arm-level data."""
import json
from math import comb
from pathlib import Path

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def upper_tail(n, k, q):
    return sum(comb(n, i)*q**i*(1-q)**(n-i) for i in range(k, n+1))

def solve(n, k, target):
    left, right = 0.0, 1.0
    for _ in range(70):
        q = (left + right)/2
        if upper_tail(n, k, q) < target:
            left = q
        else:
            right = q
    return (left + right)/2

def exact_ci(n, k, a=.05):
    lower = solve(n, k, a/2) if k else 0.0
    upper = solve(n, k+1, 1-a/2) if k < n else 1.0
    return tuple(100*p for p in (lower, upper))

def show_ci(n, k):
    return tuple(f"{p:.1f}" for p in exact_ci(n, k))

expect = {"A": ([68], [68]), "B": ([67], [67]),
          "C": ([21], [17]), "D": ([24], [24])}
for row in e["conference_2025"]["orr_cells"]:
    arm, n, rate, ci = (row["arm"], row["n_in_orr_row"],
                       row["orr_percent"], tuple(row["ci_percent"]))
    places = len(rate.split(".")[1]) if "." in rate else 0
    by_rate = [k for k in range(n+1) if f"{100*k/n:.{places}f}" == rate]
    by_ci = [k for k in range(n+1) if show_ci(n, k) == ci]
    assert (by_rate, by_ci) == expect[arm]
    print(f"{arm} [n={n}] rate matches: {by_rate} -> {show_ci(n, by_rate[0])}; "
          f"interval matches: {by_ci} -> {100*by_ci[0]/n:.4f}%")

pre = e["first_2023"]
last = e["conference_2025"]
n1, n2 = sum(pre["stage_one_randomized"]), sum(pre["stage_two_actual"])
assert (n1, n2, sum(last["stage_two_actual"])) == (265, 73, 82)
print(f"First report stage two / full randomized: {n2}/{n1} = {100*n2/n1:.4f}% "
      f"(study's distinct recorded-progression denominator: "
      f"{pre['crossover_among_documented_progression_percent']}%)")
for record in (pre, last):
    a, b = record["two_year_os_percent"]
    print(f"{record['cutoff']} reported 2y KM OS absolute difference: {a-b:.1f} pp")
print("PASS")
