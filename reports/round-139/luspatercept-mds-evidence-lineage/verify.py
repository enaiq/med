#!/usr/bin/env python3
"""Reproduce published MDS aggregate rates and descriptive contrasts offline."""
import json
from fractions import Fraction
from math import comb, erfc, sqrt
from pathlib import Path

D = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def within_rounding(value, display):
    width = Fraction(1, 2 * 10**len(display.partition(".")[2]))
    return Fraction(display) - width <= value < Fraction(display) + width


def pct(k, n):
    return Fraction(100 * k, n)


def rates(ks, ns, displays=None):
    p = [pct(k, n) for k, n in zip(ks, ns)]
    if displays is not None:
        assert all(within_rounding(a, b) for a, b in zip(p, displays))
    return [round(float(v), 9) for v in p]


def fisher(x, n, y, m):
    total = x + y

    def weight(i):
        return comb(n, i) * comb(m, total-i)

    return sum(weight(i) for i in range(max(0, total-m), min(n,total)+1)
               if weight(i) <= weight(x)) / comb(n+m,total)


def rd_quick(row):
    a, n, b, m = row
    p, q = a/n, b/m
    return p-q, p*(1-p)/n + q*(1-q)/m


def additive_interaction(first, second):
    da, va = rd_quick(first)
    db, vb = rd_quick(second)
    diff, se = da-db, sqrt(va+vb)
    return (diff*100, (diff-1.96*se)*100, (diff+1.96*se)*100, erfc(abs(diff)/(se*sqrt(2))))


def exact_binomial(k_obs, n, q):
    mass = [comb(n,k)*q**k*(1-q)**(n-k) for k in range(n+1)]
    upper = sum(mass[k_obs:])
    doublesided = sum(p for p in mass if p <= mass[k_obs])
    return float(upper), float(doublesided)


c = D["commands"]
early, final, late = c["interim"], c["final"], c["long"]
assert [sum(early[k]) for k in ("randomized","mature_efficacy","safety")] == [356,301,354]
assert [sum(final[k]) for k in ("randomized","safety")] == [363,361]
print("COMMANDS interim composite%", rates(early["composite_count"], early["mature_efficacy"], early["primary_pct"]))
print("COMMANDS interim TI only%", rates(early["only_ti_12_count"], early["mature_efficacy"], early["only_ti12_pct"]))
print("COMMANDS main composite%", rates(final["composite_count"], final["randomized"], final["composite_pct"]))
assert early["composite_count"] != early["only_ti_12_count"]

g = early["subgroups"]
assert [g["rspos"][i]+g["rsneg"][i] for i in [0,2]] == early["composite_count"]
assert [g["epo_0_200"][i]+g["epo_gt200_lt500"][i] for i in [0,2]] == early["composite_count"]
for k, row in g.items():
    a, n, b, m = row
    print(k, "rates%", rates([a,b],[n,m]), "RD pp", round(rd_quick(row)[0]*100, 9),
          "Fisher", format(fisher(*row),".10g"))
assert rd_quick(g["rsneg"])[0] < 0 < rd_quick(g["rspos"])[0]
for label, left, right in [("RS","rspos","rsneg"),("SF3B1","sf3b1m","sf3b1wt")]:
    diff, low, high, pval = additive_interaction(g[left],g[right])
    assert low > 0
    print(f"{label} unadjusted RD interaction {diff:.8f} pp [{low:.8f},{high:.8f}], P={pval:.10g}")

for k,v in early["safety_counts"].items():
    print(k,"safety%",rates(v,early["safety"],early["source_safety_display"].get(k)))
rates(early["safety_counts"]["teae_any"],early["safety"],D["domestic"]["clinical2023"]["display_causal_ae_pct"])
assert all(not within_rounding(pct(k,n),label) for k,n,label in
           zip(early["safety_counts"]["related_any"],early["safety"],D["domestic"]["clinical2023"]["display_causal_ae_pct"]))
assert late["only_ti12_duration"][0] == early["only_ti_ge12_duration_eot"][0] == D["domestic"]["filing"]["duration_display_weeks"]
assert late["only_ti12_duration"][0] != late["composite_duration"][0]
assert late["only_ti12_p"] < 0.05 < late["composite_p"]
print("Duration snapshots, interim TI only, late TI only, late composite, cumulative:",
      early["only_ti_ge12_duration_eot"],late["only_ti12_duration"],late["composite_duration"],late["cumulative_duration"])

m = D["medalist"]
print("MEDALIST 8-week RBC-TI%",rates(m["rbc_ti8"],m["randomized"],["37.9","13.2"]))
print("MEDALIST 12-week RBC-TI% over weeks 1–24 / 1–48:",
      rates(m["rbc_ti12_24weeks"],m["randomized"],["28.1","7.9"]),
      rates(m["rbc_ti12_48weeks"],m["randomized"],["33.3","11.8"]))
assert m["prior_esa_count"] == 218 < sum(m["randomized"])

b = D["mds004"]
total = sum(b["country_n"])
assert total == b["enrolled"] and b["single_arm"]
assert within_rounding(pct(m["rbc_ti8"][1],m["randomized"][1]),"13")
pupper, ptwo = exact_binomial(sum(b["rbc_ti8"]),total,Fraction(str(b["fixed_historical_probability"])))
assert pupper == ptwo < .0001
assert b["longest_ti8_duration_median_range"][0] > b["rate_window"][1]
print("MDS-004 8wk/12wk percentages, countries then pooled:",
      rates(b["rbc_ti8"]+[sum(b["rbc_ti8"])],b["country_n"]+[total],["60","60","60"]),
      rates(b["rbc_ti12"]+[sum(b["rbc_ti12"])],b["country_n"]+[total],["45","40","43"]))
print(f"MDS-004 exact binomial (historical fixed baseline only): upper={pupper:.10g}, two-sided={ptwo:.10g}.")
