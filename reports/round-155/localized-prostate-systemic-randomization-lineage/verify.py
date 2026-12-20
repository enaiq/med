#!/usr/bin/env python3
"""Offline arithmetic on published aggregates; no trial records."""
import json
import sys
from decimal import Decimal
from math import sqrt
from pathlib import Path

src = sys.stdin if "--stdin" in sys.argv else Path(__file__).with_name("evidence.json").open(encoding="utf-8")
with src:
    e = json.load(src)

def pp(x,y):
    return Decimal(str(x)) - Decimal(str(y))

p = e["proteus"]
m, s = p["main"], p["substudy"]
assert s["nonoverlap_with_main_explicit"]
assert sum(m["n"]) == 2109 and sum(s["n"]) == 408
assert sum(m["n"]+s["n"]) == p["registered_total_actual"] == 2517
assert list(p["caca_reported_pathology_as_separate_endpoint_pct"].values()) == m["pathology_composite_reported_percent"]
print(f"PROTEUS N: {sum(m['n'])} + {sum(s['n'])} = {p['registered_total_actual']}; distinct reported randomizations")
print(f"Composite reported between-arm difference: {pp(*m['pathology_composite_reported_percent']):+.1f} pp")
print(f"5-year MFS reported between-arm difference: {pp(*m['five_year_MFS_percent']):+.1f} pp")
assert round(m["MFS_p_ASCO"], 2) == m["MFS_p_NEJM"]
assert pp(*s["three_year_efs_percent"]) == 22

sw = e["swog_s9921"]
assert all("ADT" in x for x in sw["arm_order"])
assert pp(*sw["ten_year_os_percent"]) == 1
print(f"S9921 listed arm difference: {pp(*sw['ten_year_os_percent']):+.1f} pp; design expectation recorded separately")

ca = e["calgb90203"]
assert pp(*ca["three_year_BPFS_primary_pct"]) == 5
assert ca["three_year_difference_CI_pp"][0] < 0 < ca["three_year_difference_CI_pp"][1]
assert ca["overall_BPFS_HR"]["ci"][-1] < 1
print(f"CALGB primary fixed-time difference: {pp(*ca['three_year_BPFS_primary_pct']):+.1f} pp (reported P={ca['three_year_p']:.2f}); overall HR is a different estimate")

r = e["rtog0521"]
early = r["early_2019"]
late = r["late_2023"]
assert sum(r["eligible_per_arm"]) == 563 < r["enrolled"]
old, corrected = early["dfs_before_erratum"], early["dfs_after_2021_erratum"]
assert old["p"] < 0.05 < corrected["p"]
assert pp(old["pct"][1],corrected["pct"][1]) == Decimal("0.2")
assert late["DM_p_in_body"] == .59 and r["corrigendum_2024"]["DM_corrected_logrank_p"] == .29
assert late["DM_CI95_in_abstract"] == late["DFS_CI95_in_abstract"]

def rounding_support_for_geometric_center(ci):
    l,u = ci
    eps = .005
    return sqrt((l-eps)*(u-eps)),sqrt((l+eps)*(u+eps))

def check(label, hr, ci, want):
    lo, hi = rounding_support_for_geometric_center(ci)
    hlo,hhi = hr-.005,hr+.005
    compatible = max(lo,hlo) < min(hi,hhi)
    assert compatible == want
    print(f"{label}: printed HR {hr:.2f}, interval {ci[0]:.2f} to {ci[1]:.2f}; possible log-Wald center [{lo:.7f},{hi:.7f}); overlap={compatible}")

check("RTOG late abstract DM", late["DM_HR"], late["DM_CI95_in_abstract"], False)
check("RTOG late abstract DFS", late["DFS_HR"], late["DFS_CI95_in_abstract"], True)
check("RTOG late main text DM", late["DM_HR"], late["DM_CI95_in_body"], True)
print("All aggregate checks passed.")
