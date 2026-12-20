#!/usr/bin/env python3
import json
from math import comb
from pathlib import Path
import sys

e = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
def interval(k, n):
    def invert(lowest, target):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            p = (lo + hi)/2
            t = sum(comb(n, x)*p**x*(1-p)**(n-x) for x in range(lowest, n+1))
            if t < target:
                lo = p
            else:
                hi = p
        return 100 * (lo + hi)/2
    return invert(k, .025), invert(k+1, .975)
for label, r in (("China IGCS",e["china_conference"]),
                 ("Global investigator",e["global_soraya"]["investigator"]),
                 ("Global BICR",e["global_soraya"]["bicr"]),
                 ("China public filing",e["china_public_filing"])):
    k, n = r["orr_numerator"], r["orr_denominator"]
    pct = 100*k/n
    assert round(pct, 1) == r["orr_percent"]
    if "exact_ci_percent" in r:
        ci = interval(k,n)
        assert tuple(round(x,2) for x in ci) == tuple(r["exact_ci_percent"])
        print("%s %d/%d: %.6f%%; exact95 %.6f–%.6f%%" %(label,k,n,pct,*ci))
    else:
        print("%s %d/%d: %.6f%%" %(label,k,n,pct))
assert not any(round(100*k/35,1) == e["consensus_attribution"]["orr_percent"] for k in range(36))
assert e["consensus_attribution"]["median_pfs_months"] == e["global_soraya"]["bicr"]["median_pfs_months"]
assert e["consensus_attribution"]["orr_percent"] == e["global_soraya"]["investigator"]["orr_percent"]
print("For n=35, adjacent 11/35=%.6f%% and 12/35=%.6f%%; nearest published Chinese ORR and PFS units differ." % (1100/35, 1200/35))
