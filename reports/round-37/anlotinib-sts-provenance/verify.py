#!/usr/bin/env python3
"""Rebuild the ALTN-III-04 public aggregate checks using Python's standard library."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import comb, erfc, sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a = d["abstract_arm_data"]
n1, n0 = a["randomized"]
target = d["derived_under_reported_arm_denominators"]

def rounded(k, n, places=1):
    return (100 * Decimal(k) / Decimal(n)).quantize(
        Decimal(10) ** -places, rounding=ROUND_HALF_UP
    )

def recover(px, n, places=1):
    result = [k for k in range(n+1) if rounded(k, n, places) == Decimal(str(px))]
    if len(result) != 1:
        raise ValueError((px, n, result))
    return result[0]

def recover_pair(pair):
    return [recover(v, n) for v,n in zip(pair, (n1,n0))]

# Rounding the control ORR to one decimal gives the company-slide display;
# the journal typesets 2.90, whereas 4/137 rounds to 2.92 at two decimals.
orr = recover_pair(a["orr"]["percent"])
assert orr == target["ORR_nearest_integer_counts"]
assert str(rounded(orr[1], n0, 2)) == "2.92"
assert recover_pair(a["dcr"]["percent"]) == target["DCR_counts"]

s = d["sources"]["nhsa_enterprise_presentation"]["safety_table"]
categories = {
    "grade3_any_counts": a["safety"]["grade3_any"]["percent"],
    "any_ae_stop_counts": a["safety"]["any_ae_stop"]["percent"],
    "fatal_ae_counts": a["safety"]["fatal_ae"]["percent"],
    "nhsa_sae_counts": s["related_sae_percent"],
    "nhsa_study_drug_stop_counts": s["discontinuation_percent"],
}
for label, rates in categories.items():
    result = recover_pair(rates)
    assert result == target[label], (label, result)
    print(label, result)
k1,k0 = recover_pair(categories["grade3_any_counts"])
p1,p0 = k1/n1,k0/n0
diff = p1-p0

def wilson(k,n,z=1.959963984540054):
    p=k/n
    g=1+z*z/n
    middle=(p+z*z/(2*n))/g
    half=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/g
    return middle-half,middle+half

l1,u1=wilson(k1,n1)
l0,u0=wilson(k0,n0)
lo=diff-sqrt((p1-l1)**2+(u0-p0)**2)
hi=diff+sqrt((u1-p1)**2+(p0-l0)**2)
total,n=k1+k0,n1+n0
def weight(k):
    return comb(n1,k)*comb(n0,total-k)
observed=weight(k1)
fisher_p=sum(
    weight(k) for k in range(max(0,total-n0),min(n1,total)+1) if weight(k)<=observed
)/comb(n,total)
p=total/n
pearson_p=erfc(abs(diff)/sqrt(2*p*(1-p)*(1/n1+1/n0)))
for got, expected in zip([100*diff,100*lo,100*hi,fisher_p,pearson_p],
    [target["grade3_any_unadjusted_difference_percentage_points"],
     *target["grade3_any_newcombe_wilson95_percentage_points"],
     target["grade3_any_fisher_two_sided_p"],
     target["grade3_any_unadjusted_pearson_p"]]):
    assert abs(got-expected)<1e-10,(got,expected)
print(f"grade3 risk difference {100*diff:+.4f} pp (95% CI {100*lo:+.4f}, {100*hi:+.4f}); Fisher p={fisher_p:.8f}, Pearson p={pearson_p:.8f}")

h = a["os_at_cutoff"]
reduction = [round(100*(1-v)) for v in (h["hr"],h["ci95"][1],h["ci95"][0])]
assert reduction == target["os_hazard_reduction_percent_point_and_interval"]
print("OS hazard reduction %, point/lower/upper", reduction)
reg = d["sources"]["registry"]
assert "first dose" in reg["registered_primary"]["description"]
assert "first dose" in reg["registered_investigator_pfs"]["description"]
assert "randomization" in reg["registered_os"]["description"]
assert "随机" in d["sources"]["nhsa_enterprise_presentation"]["efficacy_visual"]["pfs_and_os_axis"]
print("PFS time origins: first dose (registry), randomization (enterprise figure axis).")
