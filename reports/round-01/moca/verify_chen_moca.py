#!/usr/bin/env python3
"""Recompute the Chen 2013 flowchart and conflicting community ROC point.
Pure Python, aggregate counts only. Optional --sources verifies the linked
published files by SHA-256 without saving or redistributing source copies.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from urllib.request import urlopen

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
SOURCES = {
    "PMC4054575.1/PMC4054575.1.pdf": "ffc3255b31032f90fa8bdee974d2ac22e9cd7665865d990e81519a8e602b1f44",
    "PMC4054575.1/sap-25-05-296-g003.jpg": "da1558e6bfb3409177e610339a9d193c5fc078f18c19ed28bcede827743e34a5",
    "PMC4054575.1/sap-25-05-296-g005.jpg": "404b15157e9a6fe9b1fa6f45123480cafd1137ebe978852c0cdb10cdfd9bae63",
    "PMC4054575.1/PMC4054575.1.xml": "f1dfc5ce63a71d7aafdf721a1f89ac11a9b8f468413b596885146ed9a4f9da5d",
    "PMC9243636.1/PMC9243636.1.pdf": "681a0c09ddc6df9ff65b86935a8d810003b4fdf088b7008a8e11310b5ec136dc",
}

def metrics(tp, fn, fp, tn):
    n = tp + fn + fp + tn
    se = Fraction(tp, tp + fn)
    sp = Fraction(tn, tn + fp)
    ppv = Fraction(tp, tp + fp)
    npv = Fraction(tn, tn + fn)
    observed = Fraction(tp + tn, n)
    chance = Fraction((tp + fp)*(tp + fn) + (tn + fn)*(tn + fp), n*n)
    return se, sp, ppv, npv, (observed - chance)/(1 - chance)

def counts_printing_081(n):
    # Exact half-up rounding window [.805, .815); neither endpoint is possible
    # with n = 42 or 43. Other usual tie-breaking rules give the same result.
    return [k for k in range(n+1) if 805*n <= 1000*k < 815*n]

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources", action="store_true")
    args = p.parse_args()
    pd, community = (138, 58, 97, 323), (32, 10, 22, 21)
    for label, cells in (("PD", pd), ("community", community)):
        print(label, "TP,FN,FP,TN =", *cells, "Se,Sp,PPV,NPV,kappa =",
              *(f"{float(v):.4f}" for v in metrics(*cells)))
    tp = counts_printing_081(42)
    tn = counts_printing_081(43)
    assert tp == [34] and tn == [35]
    other = (tp[0], 42-tp[0], 43-tn[0], tn[0])
    print("only 0.81/0.81 community matrix:", *other)
    delta_tp, delta_fp = other[0]-community[0], other[2]-community[2]
    assert delta_tp == 2 and delta_fp == -14
    assert delta_tp*delta_fp < 0  # opposite directions: not nested
    print("differences in positives (cases, noncases):", delta_tp, delta_fp)
    print("PD cases changing label between screen and reference:", pd[1]+pd[2])
    if args.sources:
        for path, expected in SOURCES.items():
            with urlopen(BASE+path, timeout=40) as resp:
                actual = sha256(resp.read()).hexdigest()
            if actual != expected:
                raise RuntimeError(f"Source hash changed: {path}: {actual}")
            print("sha256 verified", path, actual)

if __name__ == "__main__":
    main()
