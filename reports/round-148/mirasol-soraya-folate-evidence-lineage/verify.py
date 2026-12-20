#!/usr/bin/env python3
"""Offline arithmetic for public aggregate figures in evidence.json."""
import json
import math
from pathlib import Path
import sys

d = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
)

def pct(x, n):
    return 100 * x / n

def at_least(k, n, p):
    return sum(math.comb(n, j) * p**j * (1-p)**(n-j) for j in range(k, n+1))

def binomial_limit(k, n, goal):
    lo, hi = 0.0, 1.0
    for _ in range(65):
        mid = (lo+hi)/2
        if at_least(k, n, mid) < goal:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2

def exact_ci(k, n):
    lo = 0.0 if k == 0 else binomial_limit(k, n, .025)
    hi = 1.0 if k == n else binomial_limit(k+1, n, .975)
    return 100*lo, 100*hi

c = d["comparison"]
p = c["printed"]
fields = c["fields"]
def compare(x, y):
    seen, differences, n_by_trial = 0, [], []
    for trial, xx in x.items():
        yy = y[trial]
        assert len(xx) == len(yy) == len(fields)
        n = 0
        for label, v, w in zip(fields, xx, yy):
            if v is None or w is None:
                continue
            n += 1
            if v != w:
                differences.append((trial, label, v, w))
        n_by_trial.append(n)
        seen += n
    return seen-len(differences), seen, differences, n_by_trial

ii = compare(p["IJGC"], p["JHO"])
aa = compare(p["IJGC"], p["AMS"])
assert ii == (45, 46, [("FORWARDII", "cr", "5|5%", "5|6%")], [9,6,10,11,10])
assert aa == (46, 46, [], [9,6,10,11,10])
print("IJGC↔JHO %d/%d; IJGC↔AMS %d/%d; comparable by trial %s; differing cell %s" %
      (*ii[:2], *aa[:2], ii[3], ii[2]))

r = d["phase1"]
counts = r["counts_cr_pr_sd_pd_nd"]
n = r["n"]
for key in p:
    assert p[key]["PHASE1"][4:9] == [f"{x}%" for x in counts]
assert sum(counts) == n == 46
responses = sum(counts[:2])
assert round(pct(responses,n),1) == r["reported_orr_percent"]
assert tuple(round(x,1) for x in exact_ci(responses,n)) == tuple(r["reported_orr_ci_percent"])
print("Phase I n=%d; rates=%s; absolute count ORR=%.5f%%; exact 95%% CI %.2f–%.2f%%; literal CR+PR=%d%%" %
      (n, ", ".join("%.2f%%"%pct(x,n) for x in counts), pct(responses,n),
       *exact_ci(responses,n), responses))

s = d["soraya"]
inv = s["inv_cr"] + s["inv_pr"]
bicr = s["bicr_cr"] + s["bicr_pr"]
for key in p:
    assert tuple(p[key]["SORAYA"][3:6]) == ("30.2%", "5|4.8%", "29|27.6%")
assert round(pct(inv,s["inv_n"]),1) == 32.4
assert round(pct(bicr,s["bicr_n"]),1) == 30.2
assert not [k for k in range(s["inv_n"]+1) if round(pct(k,s["inv_n"]),1)==30.2]
assert round(pct(s["n_exactly_three"],s["n_enrolled"])) == 51
assert s["prior_lines_max"] == 3
print("SORAYA: INV %d/%d=%.5f%%; BICR %d/%d=%.5f%%; n with >3=%d under eligibility, exactly 3 %d/%d=%.5f%%; integer n/105 rounding to 30.2%%: none" %
      (inv, s["inv_n"], pct(inv,s["inv_n"]), bicr, s["bicr_n"], pct(bicr,s["bicr_n"]),
       0, s["n_exactly_three"], s["n_enrolled"], pct(s["n_exactly_three"],s["n_enrolled"])))

f = d["forward_ii"]
assert round(pct(f["cr"],f["n"])) == 5
assert round(pct(f["cr"]+f["pr"],f["n"])) == 44
print("FORWARD II: CR=%d/%d=%.5f%%; ORR=%d/%d=%.5f%%" %
      (f["cr"],f["n"],pct(f["cr"],f["n"]),f["cr"]+f["pr"],f["n"],pct(f["cr"]+f["pr"],f["n"])))

m = d["mirasol"]
assert sum(m["randomized"]) == 453 and sum(m["treated_safety"]) == 425
assert [round(pct(x,n)) for x,n in zip(m["all_causality_grade3_plus"],m["treated_safety"])] == m["attributed_republication_printed_rate"]
any_r = [pct(x,n) for x,n in zip(m["all_causality_grade3_plus"],m["treated_safety"])]
related_r = [pct(x,n) for x,n in zip(m["treatment_related_grade3_plus"],m["treated_safety"])]
assert [round(x,1) for x in related_r] == [24.3,37.2]
assert m["pfs_bicr_months"][0] == float(p["JHO"]["MIRASOL"][-1])
print("MIRASOL: early INV PFS %.2f/%.2f mo; BICR %.1f/%.1f mo; randomized %s, safety %s" %
      (*m["pfs_inv_months"], *m["pfs_bicr_months"], m["randomized"], m["treated_safety"]))
print("Grade >=3: any %.5f%% / %.5f%%, related %.5f%% / %.5f%%, differences %.5f / %.5f pp." %
      (*any_r, *related_r, *(a-b for a,b in zip(any_r,related_r))))
