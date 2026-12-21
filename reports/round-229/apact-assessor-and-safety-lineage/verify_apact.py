#!/usr/bin/env python3
"""Reproduce APACT / Yin et al. checks from published, adult aggregate counts."""
import json
from math import comb, erfc, sqrt
from pathlib import Path

e = globals().get("INPUT")
if e is None:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a, w = e["apact"], e["wjcc"]

def binary_p(x, y, n, m):
    total = x + y
    denom = n * m * total * (n + m - total)
    pearson_stat = (n + m) * (x * m - y * n) ** 2 / denom
    observed = comb(n, x) * comb(m, y)
    lo, hi = max(0, total - m), min(n, total)
    fisher_num = sum(comb(n, b) * comb(m, total - b) for b in range(lo, hi + 1)
                     if comb(n, b) * comb(m, total - b) <= observed)
    return erfc(sqrt(pearson_stat / 2)), fisher_num / comb(n + m, total)

orig, cn = a["dfs"]["investigator"], a["dfs"]["china_investigator"]
assert orig["months"] == cn["months"] and orig["hr"] == cn["hr"] and orig["p_meeting"] == cn["p"]
g = sqrt(orig["ci"][0] * orig["ci"][1])
g_cn = sqrt(cn["ci"][0] * cn["ci"][1])
assert round(g, 2) == orig["hr"] and g_cn > 2.7 and orig["ci"][1] < 1 < cn["ci"][1]
print(f"log-scale interval centers: original {g:.6f}, Chinese display {g_cn:.6f}")
assert sum(a["itt"]) == 866
assert [sum(a["dfs"][k]["events"]) for k in ("independent", "investigator")] == [439, 571]
q, region, h = a["os"][1], a["asia_os"], a["hospital_os"]
assert q["cutoff"] == region["cutoff"] and h["months"] == q["months"] and h["p"] == q["p_meeting"]
assert sum(region["n"]) == 108 and sum(q["events"]) == 511
assert q["months"] != region["months"] and q["months"] == a["os"][2]["months"]
assert q["p_meeting"] != a["os"][2]["p"]
print(f"2020 OS: ITT {sum(a['itt'])} (events {sum(q['events'])}); Asia {sum(region['n'])}, medians {region['months']}")
n, m = w["n"]
r = w["neuropathy"]
mixed = sum(r["AG"][1:]), r["GEM"][0]
same_severity = sum(r["AG"][1:]), sum(r["GEM"][1:])
all_grades = sum(r["AG"]), sum(r["GEM"])
show = lambda p, q: [round(100*p/n, 1), round(100*q/m, 1)]
assert show(*mixed) == r["prose_percent"]
assert show(*same_severity) == [53.3, 0.0] and show(*all_grades) == [100.0, 23.3]
for name, pair in (("mixed severity", mixed), ("grade >=3 if exclusive", same_severity),
                   ("all grades if exclusive", all_grades)):
    p, f = binary_p(*pair, n, m)
    print(f"{name}: {pair[0]}/{n} vs {pair[1]}/{m}; Pearson {p:.8g}, Fisher {f:.8g}")
assert binary_p(*mixed, n, m)[0] > .001 and binary_p(*mixed, n, m)[1] > .001
assert binary_p(*same_severity, n, m)[1] < .001
r = w["neutropenia"]
neut = sum(r["AG"][1:]), sum(r["GEM"][1:])
assert show(*neut) == r["results_percent"] == r["discussion_print_order_after_AG_comparator_phrase"][::-1]
print(f"Grade >=3 neutropenia: {neut[0]}/{n} vs {neut[1]}/{m}")
