#!/usr/bin/env python3
"""Publication-only consistency audit; standard library, no network."""
from decimal import Decimal, getcontext
import json
from pathlib import Path
import sys

getcontext().prec = 42
D = Decimal
if sys.argv[1:] == ["--stdin"]:
    e = json.load(sys.stdin)
elif not sys.argv[1:]:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
else:
    raise SystemExit("Usage: python3 reproduce.py [--stdin]")

lam = D(e["stated_wtp"])
u = D(e["printed_precision_half_unit"])
key = "delta_cost_usd display_delta_qaly printed_inhb_qaly printed_inmb_usd icer_usd_per_qaly".split()
nmb_ranges, nhb_ranges, dcost, at_lam = [], [], [], []
for row in e["table3"]:
    c, eprint, h, b, r = [D(row[k]) for k in key]
    assert c > u and r > u and c+b > 2*u and b < 0 and h < 0
    dl, du = (c-u)/(r+u), (c+u)/(r-u)
    eff = c/r
    assert max(eprint-u, dl) <= min(eprint+u,du)
    assert dl-h-u > 0
    bl,bu = (c+b-2*u)/du,(c+b+2*u)/dl
    hl,hu = (c-u)/(du-h+u),(c+u)/(dl-h-u)
    nmb_at_lambda = lam*eff-c
    nhb_at_lambda = eff-c/lam
    nhb_bounds = (dl-(c+u)/lam,du-(c-u)/lam)
    nmb_bounds = (lam*dl-(c+u),lam*du-(c-u))
    h_fits = hl <= lam <= hu
    nmb_ranges.append((bl,bu))
    nhb_ranges.append((hl,hu))
    dcost.append(c)
    at_lam.append((nmb_at_lambda,nhb_at_lambda))
    assert nmb_bounds[1] < 0
    assert b+u < nmb_bounds[0] or b-u > nmb_bounds[1]
    assert h_fits == (row["scenario"] <= 5)
    assert (max(nhb_bounds[0],h-u) <= min(nhb_bounds[1],h+u)) == h_fits
    print(f"{row['scenario']}: deltaQ={eff:.9f}; "
          f"declared-threshold NMB={nmb_at_lambda:.4f}; NHB={nhb_at_lambda:.6f}; "
          f"NMB-implied lambda=[{bl:.5f}, {bu:.5f}], "
          f"NHB-implied lambda=[{hl:.5f}, {hu:.5f}]")


def intersect(intervals):
    a, b = max(t[0] for t in intervals), min(t[1] for t in intervals)
    assert a <= b
    return a,b


lo_nmb=intersect(nmb_ranges[:6])
hi_nmb=intersect(nmb_ranges[6:])
lo_nhb=intersect(nhb_ranges[:6])
hi_nhb=intersect(nhb_ranges[6:])
assert lo_nmb[1] < lam < hi_nmb[0]
assert lo_nhb[0] <= lam <= lo_nhb[1] < hi_nhb[0]
assert hi_nhb[0] <= hi_nmb[0] <= hi_nmb[1] <= hi_nhb[1]
assert max(3*lo_nmb[0],hi_nmb[0]) <= min(3*lo_nmb[1],hi_nmb[1])
for tag,(lo,hi) in zip(("NMB rows 0-5","NMB rows 6-7","NHB rows 0-5","NHB rows 6-7"),(lo_nmb,hi_nmb,lo_nhb,hi_nhb)):
    print(f"{tag}, intersection [{lo:.5f}, {hi:.5f}]")

savings = [dcost[0]-v for v in dcost[1:4]]
assert savings == [savings[0]*i for i in (1,2,3)]
assert sorted(e["price_reduction_pct"]["methods"]) == e["price_reduction_pct"]["table_labels"][::-1]
assert e["discount_rates_pct"]["methods_scenarios_4_5"] == e["discount_rates_pct"]["table_labels_scenarios_4_5"][::-1]
print("Scenarios 1-3 cost saving:",", ".join(f"{v:.2f}" for v in savings))
m=e["scenario7_printed_ly"]
ly=D(m["combination"])-D(m["control"])
dy=D(m["increment"])
assert ly + 2*u < dy-u
print(f"Scenario 7 LY difference intervals [{ly-2*u:.3f}, {ly+2*u:.3f}] and "
      f"[{dy-u:.3f}, {dy+u:.3f}]")
