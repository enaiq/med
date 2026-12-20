#!/usr/bin/env python3
"""Public aggregate checks for IMCgp100-202 and GEM-1402. Standard library only."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import sys


def pct(k, n):
    return 100 * F(k, n)


def disp(x, ref):
    return str((Decimal(x.numerator) / Decimal(x.denominator)).quantize(
        Decimal(ref), rounding=ROUND_HALF_UP))


def half_unit(label):
    digits = len(label.partition(".")[2])
    return F(1, 2 * 10 ** digits)


def feasible_n(count, label):
    rate = F(label)
    half = half_unit(label)
    # Half-up displays this positive value for [rate-half, rate+half).
    lo, hi = F(100*count)/(rate+half), F(100*count)/(rate-half)
    return range(max(count, lo.numerator//lo.denominator+1), hi.numerator//hi.denominator+1)


def ess_upper(weights, original):
    return sum(weights) ** 2 / sum(w*w/n for w,n in zip(weights, original))


def ess_upper_rounded(labels, original):
    w = [F(x) for x in labels]
    h = [half_unit(x) for x in labels]
    upper, lower = [a+b for a,b in zip(w,h)], [a-b for a,b in zip(w,h)]
    return sum(upper) ** 2 / sum(a*a/n for a,n in zip(lower,original))


def smd(p,q):
    return float(p-q)/sqrt(float((p*(1-p)+q*(1-q))/2))


def main(d):
    s, domest, ipw = d["study202"],d["domestic"],d["indirect"]
    ra, sa = s["randomized"], s["treated"]
    cr, ct = s["control_fda_randomized"], s["control_fda_treated"]
    assert sum(ra) == 378 and sum(cr) == ra[1] == 126 and sum(ct) == sa[1] == 111
    hvi = s["hvi_display"]
    assert sum(hvi["n"]) == 143 and sum(hvi["n"]) - hvi["arm_total"] == 17
    cases = [list(feasible_n(k,p)) for k,p in zip(hvi["n"],hvi["pct"])]
    assert cases[0] == [146,147] and max(cases[1]) == 128 and max(cases[2]) == 127
    assert not set.intersection(*map(set,cases))
    assert [disp(pct(n,126),p) for n,p in zip(cr,hvi["pct"])] == hvi["pct"]
    assert disp(pct(ct[0],111),"82") == "82"
    print("FDA allocation / treated:",ra,sa,cr,ct)
    print("HVI counts sum",sum(hvi["n"]),"common plausible denominators",
          sorted(set.intersection(*map(set,cases))),"component ranges",
          [(min(x),max(x)) for x in cases])
    print("Pembrolizumab percentages: quoted 120/126, actual allocation 103/126, treated 91/111",
          *[f"{float(v):.6f}" for v in (pct(120,126),pct(103,126),pct(91,111))])

    original = s["versions"]["initial"]["OS_12mo_NEJM_pct"]
    assert domest["BJ2021"]["OS_pct"] == domest["BJ2024"]["OS_pct"] == original
    assert domest["BJ2024"]["arm_1year"] == ipw["abstract_labels_1year"]
    assert domest["BJ2021"]["arm_1year"] == ipw["intro_labels_1year"]
    assert ipw["abstract_labels_1year"][1] != ipw["intro_labels_1year"][1]
    assert ipw["table2"]["OS_12mo_pct"] == domest["BJ2024"]["weighted_teb_vs_NI_OS_pct"]
    assert ipw["table3"]["OS_12mo_pct"] == ["60","52"]

    t2, t3 = ipw["table2"],ipw["table3"]
    gem_sub_minimum_overlap = max(0,t2["observed"][1]+t3["observed"][1]-ipw["GEM_source_n"])
    assert gem_sub_minimum_overlap == 38
    print("GEM-1402 reuse minimum of 52-person union:",gem_sub_minimum_overlap)
    pembro_minimum_outside = max(0,t3["observed"][0]-ct[0])
    pembro_maximum_outside = min(t3["observed"][0],cr[0]-ct[0])
    assert (pembro_minimum_outside,pembro_maximum_outside) == (4,12)
    print("Conditional intended-pembrolizumab overlap bound: outside treated", (4,12))
    for t in (t2,t3):
        o,w = t["external_observed_locations"],t["external_weighted_locations"]
        assert sum(o) == t["observed"][1]
        exact, conservative = ess_upper(list(map(F,w)),o),ess_upper_rounded(w,o)
        print(t["index_label"],"external #, displayed weight sum",sum(o),float(sum(map(F,w))),
              "ESS upper bounds",f"{float(exact):.6f}",f"{float(conservative):.6f}")
        assert exact <= conservative < sum(o)
    assert ess_upper_rounded(t2["external_weighted_locations"],t2["external_observed_locations"]) < F("37.26")
    assert ess_upper_rounded(t3["external_weighted_locations"],t3["external_observed_locations"]) < F("39.72")
    observed = smd(F(t2["target_observed_locations"][0],t2["observed"][0]),
                   F(t2["external_observed_locations"][0],t2["observed"][1]))
    weights = list(map(F,t2["external_weighted_locations"]))
    weighted = smd(F(t2["target_observed_locations"][0],t2["observed"][0]), weights[0]/sum(weights))
    print("Extrahepatic-only SMD before vs descriptive weighted",f"{observed:.6f}",f"{weighted:.6f}")

    g = d["gem"]
    assert g["primary_12mo"]["CI"] == g["editorial_24mo"]["CI"]
    gap = F(g["editorial_24mo"]["CI"][0])-F(g["editorial_24mo"]["point"])
    assert gap == F("11.9")
    low,high = map(F,g["danish_public_sponsor_24mo"]["CI"])
    assert low < F(g["editorial_24mo"]["point"]) < high
    print("GEM-1402 24-month editorial point below cited lower limit (pp):",float(gap))
    print("OK: public aggregate checks reproduced")


if __name__ == "__main__":
    raw = sys.stdin.read() if sys.argv[1:] == ["--stdin"] else Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
    main(json.loads(raw))
