#!/usr/bin/env python3
"""Reproduce displayed rates and support/rounding checks using published totals only."""
import json
from fractions import Fraction as F
from math import comb, sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def pct(events, n):
    return F(100 * events, n)

def interval(value, decimals=1):
    v = F(str(value))
    eps = F(1, 2 * 10**decimals)
    return v - eps, v + eps

def at_display(exact, displayed, decimals=1):
    lo, hi = interval(displayed, decimals)
    return lo <= exact < hi

def cap_sd_bound(mean_displayed, cap, n_lower):
    lo, hi = interval(mean_displayed)
    lower, upper = max(F(0), lo), min(F(cap), hi)
    target = min(max(F(cap, 2), lower), upper)
    return sqrt(float(F(n_lower, n_lower - 1) * target * (cap - target)))

def exact_one_sided(k, n1, m, n2):
    """Descriptive one-sided Fisher tail for the unstratified aggregate 2x2 table."""
    successes = k + m
    denominator = comb(n1 + n2, successes)
    return F(sum(comb(n1, s) * comb(n2, successes - s)
                 for s in range(k, min(n1, successes) + 1)
                 if successes - s <= n2), denominator)

p2 = d["phase2"]
key = d["keynote811"]
ia1 = key["ia1"]
groups = ia1["cps_groups"]
arm_ns = ia1["n_by_arm"]
arm_yes = ia1["response_by_arm"]
t, c = [pct(k, n) for k, n in zip(arm_yes, arm_ns)]
assert all(at_display(f, p) for f,p in zip((t,c), ia1["orr_percent"]))
assert p2["enrolled"] == d["china_print"]["CN22_mixed_paragraph"]["enrolled"]
p2_orr = pct(p2["orr"]["events"], p2["orr"]["denominator"])
p2_pfs_bin = pct(p2["six_month_pfs_binary"]["events"], p2["six_month_pfs_binary"]["denominator"])
assert at_display(p2_orr, p2["orr"]["reported_percent"], 0)
assert at_display(p2_pfs_bin, p2["six_month_pfs_binary"]["reported_percent"], 0)
candidates = [(k,n) for n in range(1, sum(arm_ns) + 1) for k in range(n + 1)
              if at_display(pct(k,n), d["china_print"]["CN22_mixed_paragraph"]["orr_percent"])]
before_38 = [item for item in candidates if item[1] <= p2["enrolled"]]
assert before_38 == [] and candidates[0] == (29,39)
print(f"Phase II: 32/35={float(p2_orr):.6f}%; 26/37={float(p2_pfs_bin):.6f}%; "
      f"74.4% feasible at n<=37: {len(before_38)}; first feasible {candidates[0][0]}/{candidates[0][1]}")
print(f"IA1 ORR={float(t):.6f}%/{float(c):.6f}%; crude delta={float(t-c):.6f} pp; "
      f"crude relative increase={float(100*(t/c-1)):.6f}%")
print("IA1 one-sided aggregate Fisher (different from stratified reported p): "
      f"{float(exact_one_sided(arm_yes[0],arm_ns[0],arm_yes[1],arm_ns[1])):.9f}")

assert sum(g["total_n"] for g in groups) == sum(arm_ns)
assert sum(g["total_response"] for g in groups) == sum(arm_yes)
nplus,rplus = groups[0]["total_n"],groups[0]["total_response"]
joint = []
mislabeled = []
for n_t in range(1, arm_ns[0]):
    n_c = nplus - n_t
    if not 0 < n_c < arm_ns[1]:
        continue
    n_tm,n_cm = arm_ns[0]-n_t,arm_ns[1]-n_c
    for r_t in range(n_t+1):
        r_c = rplus-r_t
        r_tm,r_cm = arm_yes[0]-r_t,arm_yes[1]-r_c
        if not (0 <= r_c <= n_c and 0 <= r_tm <= n_tm and 0 <= r_cm <= n_cm):
            continue
        ds = pct(r_t,n_t)-pct(r_c,n_c), pct(r_tm,n_tm)-pct(r_cm,n_cm)
        sol = (r_t,n_t,r_c,n_c,r_tm,n_tm,r_cm,n_cm)
        if all(at_display(delta,g["unstratified_difference_pp"]) for delta,g in zip(ds,groups)):
            joint.append(sol)
        if all(at_display(p,published) for p,published in
               zip((pct(r_t,n_t),pct(r_c,n_c)),d["china_print"]["CNCA_first_interim"]["orr_percent"])):
            mislabeled.append((sol,ds[0]))
assert joint == [(89,117,57,112,10,16,11,19)]
assert len(mislabeled)==1 and mislabeled[0][0][:4]==(90,121,56,108)
assert not at_display(mislabeled[0][1],groups[0]["unstratified_difference_pp"])
r1,n1,r0,n0,s1,m1,s0,m0 = joint[0]
assert [n1,n0] == groups[0]["n_by_arm"]
assert all(at_display(p,q) for p,q in zip((pct(r1,n1),pct(r0,n0)),groups[0]["published_fraction_percent"]))
print(f"IA1 CPS>=1: {r1}/{n1}={float(pct(r1,n1)):.6f}%; {r0}/{n0}={float(pct(r0,n0)):.6f}%; "
      f"delta={float(pct(r1,n1)-pct(r0,n0)):.6f} pp")
print(f"IA1 CPS<1: {s1}/{m1}={float(pct(s1,m1)):.6f}%; {s0}/{m0}={float(pct(s0,m0)):.6f}%; "
      f"delta={float(pct(s1,m1)-pct(s0,m0)):.6f} pp")
print(f"IA1 CPS>=1 forcing the review's rates: 90/121 and 56/108; delta={float(mislabeled[0][1]):.6f} pp")

flow = key["study_flow"]
assert sum(flow["global_randomized"] + flow["japan_sox_randomized"])==flow["registry_total"]
assert sum(ia1["safety_by_arm"]) == ia1["total_randomized_at_cutoff"]-1
assert sum(arm_ns) == 264 and sum(flow["global_randomized"])==698
final = key["os_final"]
for n_name, r_name, pct_name in [
    ("n_by_arm","orr_by_arm","orr_percent"),
    ("cps_ge1_n_by_arm","cps_ge1_response_by_arm","cps_ge1_orr_percent")
]:
    v = [pct(k,n) for k,n in zip(final[r_name],final[n_name])]
    assert all(at_display(a,b) for a,b in zip(v,final[pct_name]))
    print(f"Final {pct_name}: " + "/".join(f"{float(i):.6f}%" for i in v))

trial059 = d["keynote059"]
assert trial059["complete_response"]+trial059["partial_response"]==trial059["response"]
j = pct(trial059["response"],trial059["n"])
q = pct(trial059["complete_response"],trial059["n"])
assert at_display(j,d["china_print"]["CN22_k059"]["pfs_label_percent"])
assert at_display(q,d["china_print"]["CN22_k059"]["cr_percent"])
print(f"KEYNOTE-059 response={float(j):.6f}%; CR={float(q):.6f}%")

e=d["exposure"]
for arm,mean,sd in zip(("pembrolizumab","placebo"), e["means"], e["sds"]):
    maxsd=cap_sd_bound(mean,e["scenario_assumed_max_cycles"],e["conservative_min_per_arm_n"])
    lo,_=interval(sd)
    assert maxsd<float(lo)
    print(f"{arm}: SD upper bound under cap 8, n>=3: {maxsd:.6f} vs observed SD >= {float(lo):.2f}")
