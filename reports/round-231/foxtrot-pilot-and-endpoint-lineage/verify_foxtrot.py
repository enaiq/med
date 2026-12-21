#!/usr/bin/env python3
"""FOxTROT reproducibility checks using only public aggregate counts."""
import json
from math import comb, erfc, sqrt
from pathlib import Path

e = globals().get("INPUT")
if e is None:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
t = e["trial"]
p, m, c = (t[k] for k in ("pilot", "mature", "domestic_2023"))
assert sum(p["n"]) == 150 and p["nested_allocated_panitumumab_total"] <= p["nested_n"] <= sum(p["n"])
lower = p["n"][0] - p["nested_allocated_panitumumab_total"]
assert lower == 53
print(f"Pilot preoperative group n={p['n'][0]}; all allocations to added arm {p['nested_allocated_panitumumab_total']}; at least {lower} outside")
assert p["component_contrast"]["pilot"] != p["component_contrast"]["csco"]

n, k = m["n"]
x, y = m["events"]
assert n+k == 1053 and sum(m["nested_public_comparison_arms"]) == 270 < n
assert [round(100*x/n,1), round(100*y/k,1)] == m["printed_pct"] == c["printed_pct_order_control_first"][::-1]
assert c["p"] == m["p"]
def binary_tests(x, y, n, k):
    s = x+y
    stat = (n+k) * (x*k-y*n)**2 / (n*k*s*(n+k-s))
    obs = comb(n,x) * comb(k,y)
    f = sum(comb(n,i) * comb(k,s-i) for i in range(max(0,s-k),min(n,s)+1)
            if comb(n,i)*comb(k,s-i) <= obs) / comb(n+k,s)
    return erfc(sqrt(stat/2)), f
crude = (x/n)/(y/k)
print(f"Primary: {x}/{n} vs {y}/{k}; crude ratio={crude:.8f}, absolute difference={(x/n-y/k)*100:+.6f} pp")
assert round(crude,2) == .79 and round(crude,2) != m["logrank_rate_ratio"]
pc, fc = binary_tests(x,y,n,k)
print(f"Binary comparison, not trial time-to-event analysis: Pearson {pc:.6f}; Fisher {fc:.6f}")
u,v = m["disease_free_at_two_years"]["numerators"]
assert [round(100*u/n,1),round(100*v/k,1)] == m["disease_free_at_two_years"]["printed_pct"]
pd, fd = binary_tests(u,v,n,k)
assert round(pd,3) == m["disease_free_at_two_years"]["p"]
print(f"Two-year disease-free cross-check: Pearson {pd:.6f}, Fisher {fd:.6f}")
d1,d2 = n-u-x, k-v-y
assert (d1,d2) == (4,6) and d1+d2 == m["noncancer_deaths_within_two_years_total"]
print(f"Common-denominator count complements differ by {d1}+{d2}={d1+d2}; no patient linkage inferred")
