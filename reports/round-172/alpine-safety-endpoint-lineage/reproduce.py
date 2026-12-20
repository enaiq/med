#!/usr/bin/env python3
"""Recompute only public ALPINE aggregate numbers, offline."""
from datetime import date
from decimal import Decimal as D
import json
from math import erfc, sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
g = d["clinical"]
early, last = g["final_orr"], g["final_pfs"]
assert sum(g["randomized"]) == 652
assert sum(early["treated_safety_arms"]) == sum(last["treated_safety_arms"]) == 648
assert date.fromisoformat(early["cutoff"]) < date.fromisoformat(last["cutoff"])
for s in (early,last):
    assert [round(100*k/n,1) for k,n in zip(s["af_or_flutter_counts"],s["treated_safety_arms"])] == s["af_or_flutter_print_percent"]
    print(f"{s['cutoff']} combined AF/flutter: {s['af_or_flutter_counts']} / {s['treated_safety_arms']} "
          f"-> {s['af_or_flutter_print_percent']}%")

n,m = early["treated_safety_arms"]
x,y = early["af_or_flutter_counts"]
p,q = x/n,y/m
rd = p-q
se = sqrt(p*(1-p)/n+q*(1-q)/m)
ci = [100*(rd+j*1.959963984540054*se) for j in (-1,1)]
wald_p = erfc(abs(rd)/se/sqrt(2))
assert round(100*rd,1) == early["cadth_absolute_diff_pp"]
assert [round(t,1) for t in ci] == early["cadth_absolute_ci_pp"]
assert round(wald_p,4) == early["cadth_p"]
print(f"Early absolute difference: {100*rd:.5f} pp; unpooled Wald 95% CI {ci[0]:.4f} to {ci[1]:.4f}; p={wald_p:.7f}.")

lit = list(map(lambda v:D(str(v)),d["domestic"]["review"]["interim_12mo_pfs_percent"]))
src = list(map(lambda v:D(str(v)),g["interim"]["pfs_percent"]))
assert [a-b for a,b in zip(src,lit)] == [D("0.2"),D("0")]
assert lit[0]+D("0.05") < src[0]-D("0.05")
print(f"Interim 12-month PFS at displayed precision: review {lit}; first sources {src}; difference [0.2, 0.0] pp.")

china = g["china_2023_conference"]
assert china["n"] == g["china_2024_journal"]["n"]
assert sum(china["n"]) == 90
away = [a-b for a,b in zip(g["randomized"],china["n"])]
assert away == [280,282]
x,y = (D(str(china["p"])),D(str(d["domestic"]["nhsa"]["claimed_china_p"])))
assert x/y == 10 and china["pfs_hr"] == d["domestic"]["nhsa"]["claimed_china_hr"]
print(f"Published statements for China: same displayed HR={china['pfs_hr']:.2f}, nominal conference P={x}, "
      f"company form P={y}; displayed ratio={x/y:.0f}.")
print(f"China cohort {china['n']} is contained in global {g['randomized']}; nominal within-group tests are different from interaction.")
