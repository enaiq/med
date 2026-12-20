#!/usr/bin/env python3
"""Recalculate only the public aggregate fields listed in evidence.json."""
import json
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from math import comb, exp, prod
from pathlib import Path

j = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
D = Decimal

def pct(k, n, places=1):
    return (D(k) * 100 / D(n)).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)

def integer_candidates(target, den):
    return [i for i in range(den + 1) if pct(i, den) == D(target)]

def exact_rx2(ns, ks):
    """Two-sided probability ordering, fixed both margins, exact integer weights."""
    total, k_total = sum(ns), sum(ks)
    observed = prod(comb(n, k) for n, k in zip(ns, ks))
    tails, n_valid = 0, 0
    for rest in product(*(range(n+1) for n in ns[:-1])):
        last = k_total - sum(rest)
        if 0 <= last <= ns[-1]:
            n_valid += 1
            weight = prod(comb(n, k) for n, k in zip(ns, (*rest, last)))
            if weight <= observed:
                tails += weight
    return tails / comb(total, k_total), n_valid

def pearson_rx2(rows):
    sizes = list(map(sum, rows))
    total = sum(sizes)
    col = [sum(z) for z in zip(*rows)]
    exp_counts = [[n*k/total for k in col] for n in sizes]
    stat = sum((o-e)**2/e for a,b in zip(rows,exp_counts) for o,e in zip(a,b))
    assert len(rows) == 3  # df=2, survival is exp(-x/2)
    return stat, exp(-stat/2)

nifty = j["nifty_public_counts"]
nal = j["naliricc_public_counts"]
k = nifty["fas_by_arm"]
assert sum(k) == nifty["fas_global"] == 174
assert nifty["randomized"] - nifty["fas_global"] == 4
assert sum(nal["randomized_by_arm"]) == sum(nal["intrahepatic_extrahepatic_gallbladder"]) == 100
for i, n in enumerate(k):
    assert sum(nifty[x][i] for x in ("intrahepatic_by_arm","extrahepatic_by_arm",
                                    "gallbladder_by_arm")) == n
correct = [pct(sum(nifty["intrahepatic_by_arm"]),sum(k),0),
           pct(nal["intrahepatic_extrahepatic_gallbladder"][0],sum(nal["randomized_by_arm"]),0)]
assert correct == list(map(D, j["cross_trial_print"]["asco_2026_named_mapping"]))
assert list(reversed(correct)) == list(map(D, j["cross_trial_print"]["reported_pct_sequence"]))
print("Named iCCA percentages, NIFTY / NALIRICC:", correct)
first, newer = nifty["first_cc_report"], nifty["rereview"]
assert first["os_mo"] == nifty["chinese_media_os"]["display_os_mo"]
assert D(first["os_p"]).quantize(D(".001"),rounding=ROUND_HALF_UP) == D(nifty["chinese_media_os"]["display_p"])
assert first["os_hr"] != nifty["chinese_media_os"]["display_hr"]
print("NIFTY same median and displayed p, author HR / Chinese report HR:",
      first["os_hr"], nifty["chinese_media_os"]["display_hr"])
assert [integer_candidates(v,88) for v in [first["center_orr_pct"][0],newer["center_orr_pct"][0],
         newer["investigator_orr_pct"][0]]] == [[13],[11],[17]]
front = j["frontiers_print"]
d = front["prior_treatment_ge_6_nifty"]
assert integer_candidates(d["printed_percent"],d["denominator"]) == []
assert pct(d["n"], d["denominator"]) == D(d["same_31_gallbladder_printed_percent"])
assert pct(d["n"], d["denominator"],0) == D(d["original_percent_integer"])
print("Prior >=6 months 31/88:",pct(d["n"],d["denominator"]),"; 30.4% candidates:",
      integer_candidates(d["printed_percent"],d["denominator"]))
assert pct(front["orr"]["n"][1],front["n"][1]) == D(first["center_orr_pct"][0])
assert front["orr"]["nifty_pfs_mo"] == newer["center_pfs_mo"][0]
print("NIFTY ORR numerator candidates: initial 13; updated central 11, investigator 17.")

g = front["sex_female_male"]
assert list(map(sum,g)) == front["n"]
chi,p = pearson_rx2(g)
xf,support = exact_rx2(front["n"],[z[0] for z in g])
assert abs(p-0.8246505498164964) < 1e-12
assert abs(xf-0.8187704388006541) < 1e-12
print(f"Sex: Pearson chi2={chi:.9f}, p={p:.9f}; exact p={xf:.9f}, support={support}")

ss = front["n"]
ns_eval = [n-k for n,k in zip(ss,front["not_evaluable"])]
pv = dict()
for metric in ("orr","dcr"):
    out = front[metric]
    pv[metric] = []
    for i in (1,2):
        ks = [out["n"][0],out["n"][i]]
        p_value,_ = exact_rx2([ss[0],ss[i]],ks)
        pv[metric].append(p_value)
        reported = out["p_vs_present"][i-1]
        show = D(str(p_value)).quantize(D(1).scaleb(D(reported).as_tuple().exponent),
                                      rounding=ROUND_HALF_UP)
        print(f"{metric} vs {front['cohort_order'][i]}: P={p_value:.9f}, published={reported}")
        if (metric,i) != ("dcr",1):
            assert show == D(reported)
        else:
            assert show != D(reported)
assert abs(pv["dcr"][0]-0.0017186161318972892) < 1e-12
ks = front["dcr"]["n"][:2]
for m,n in product((ss[0],ns_eval[0]),(ss[1],ns_eval[1])):
    p_value,_ = exact_rx2([m,n],ks)
    print(f"NIFTY DCR denominator scenario {m}/{n}: P={p_value:.9f}")
print("All offline assertions passed.")
