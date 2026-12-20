#!/usr/bin/env python3
"""Offline reproduction from the public aggregate evidence.json; no network."""
import json
import math
from pathlib import Path
from statistics import NormalDist
import sys

if sys.argv[1:] == ["--stdin"]:
    e = json.load(sys.stdin)
elif not sys.argv[1:]:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
else:
    raise SystemExit("Usage: python3 reproduce.py [--stdin]")


def fisher_two_sided(a, n1, c, n2):
    numerator = lambda t: math.comb(n1, t) * math.comb(n2, a + c - t)
    mass = numerator(a)
    possible = range(max(0, a + c - n2), min(n1, a + c) + 1)
    return sum(numerator(t) for t in possible if numerator(t) <= mass) / math.comb(n1 + n2, a + c)


def logit_dl(rows):
    points, vi = [], []
    for x, n in rows:
        assert n > 0 and 0 <= x <= n
        adj = 0.5 if x in (0, n) else 0.0
        suc, fail = x + adj, n - x + adj
        points.append(math.log(suc / fail))
        vi.append(1.0 / suc + 1.0 / fail)
    wi = [1.0 / x for x in vi]
    s = sum(wi)
    m = sum(y * w for y, w in zip(points, wi)) / s
    q = sum(w * (y - m) ** 2 for y, w in zip(points, wi))
    df = len(rows) - 1
    tau2 = max(0.0, (q - df) / (s - sum(w ** 2 for w in wi) / s))
    wstar = [1.0 / (v + tau2) for v in vi]
    sstar = sum(wstar)
    mu = sum(y * w for y, w in zip(points, wstar)) / sstar
    half = NormalDist().inv_cdf(.975) / math.sqrt(sstar)
    expit = lambda y: 1.0 / (1.0 + math.exp(-y))
    return (sum(x for x, _ in rows), sum(n for _, n in rows),
            expit(mu), expit(mu - half), expit(mu + half), q, tau2,
            max(0.0, (q - df) / q) if q else 0.0)


d = e["subgroup_design"]
assert sum(d["review_table2_allocated"]) == d["source_report_total"] == 40
assert sum(d["original_abstract_evaluable"]) == 32
assert sum(d["original_abstract_attained"]) == 14
assert all(x <= y <= z for x, y, z in zip(d["original_abstract_attained"], d["original_abstract_evaluable"], d["review_table2_allocated"]))
print("Kerkhofs design comparison: reported allocations", d["review_table2_allocated"],
      "evaluable", d["original_abstract_evaluable"], "attained", d["original_abstract_attained"])

f = e["firm_act"]
n1, n2 = f["randomized"]
x1, x2 = f["actual_alternative_from_original_arm"]
assert (n1 + n2) == f["registry_actual_enrollment"] == 304
assert [x2, x1] == f["actual_alternative_group_second_therapy_order"]
assert x1 + x2 == 185 and (n1 - x1) + (n2 - x2) == 119
r1, r2 = f["response_event"]
p = fisher_two_sided(r1, n1, r2, n2)
assert p < .001
print(f"FIRM-ACT randomized ORR: {r1}/{n1}, {r2}/{n2}; Fisher p={p:.12f}")
print(f"Actual alternate among original arms: {x1}/{n1}={100*x1/n1:.6f}%, "
      f"{x2}/{n2}={100*x2/n2:.6f}%; descriptive only")

a_printed = f["first_line_pfs_months"]["results_abstract_figure2_text"]
a_discussion = f["first_line_pfs_months"]["discussion"]
b_printed = f["second_line_pfs_months"]["results_abstract"]
b_discussion = f["second_line_pfs_months"]["discussion"]
assert a_printed == f["csco_first_line_pfs"] == f["pumch_first_line_pfs"]
assert b_printed == f["csco_second_line_pfs"]
assert sum(x != y for x, y in zip(a_printed+b_printed, a_discussion+b_discussion)) == 3
print("FIRM-ACT first line, Results vs Discussion:", a_printed, a_discussion)
print("FIRM-ACT second line, Results vs Discussion:", b_printed, b_discussion)

m = e["three_month_pool"]
rows = [tuple(x[key] for key in ("x", "n")) for x in m["inputs"]]
s = logit_dl(rows)
p_pub = m["printed"]
assert s[:2] == (p_pub["sum_events"], p_pub["sum_evaluable"])
assert [round(v * 100) for v in s[2:5]] == [p_pub["percentage"]] + p_pub["CI_percentage"]
assert round(s[7] * 100) == p_pub["I2_percentage"]
assert rows[4] == tuple(m["mauclere"]["month_3_snapshot"])
w = logit_dl(rows[:4] + [tuple(m["mauclere"]["during_months_1_to_3_at_least_once"])] + rows[5:])
assert w[:2] == (s[0] + 3, s[1])
x, n = m["daffara"]["secondary_table_at_three_months"]
assert (x, n) == rows[5] and round(x / n * 100) != m["daffara"]["secondary_copied_pct"]
n_alt = m["daffara"]["hypothetical_3_month_denominator"]
assert round(x / n_alt * 100) == m["daffara"]["secondary_copied_pct"]
print(f"Daffara: published extraction {x}/{n} = {100*x/n:.6f}%; conditional denominator {n_alt}: {100*x/n_alt:.6f}%")
for k, values in [
    ("Published Table 5 counts", s),
    ("Mauclere-Denost 10/22 only", w),
    ("Daffara hypothetical 8/16 only", logit_dl(rows[:5]+[(x, n_alt)])),
    ("Omit Daffara only", logit_dl(rows[:5])),
]:
    x_all, n_all, prop, lo, hi, q, tau2, i2 = values
    print(f"{k}: {x_all}/{n_all}; RE={100*prop:.6f}% [{100*lo:.6f}, {100*hi:.6f}]; "
          f"Q={q:.9f}, tau2={tau2:.9f}, I2={100*i2:.6f}%")
