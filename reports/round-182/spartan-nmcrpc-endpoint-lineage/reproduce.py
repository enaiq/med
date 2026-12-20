#!/usr/bin/env python3
"""Reproduce the clinical aggregate comparisons from the adjacent evidence.json."""
from decimal import Decimal, ROUND_HALF_UP
from json import loads
from math import exp, isclose, sqrt
from pathlib import Path
from statistics import NormalDist

ev = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
v = ev["values"]
a, b = v["randomized"]
m, t, p = (v["first"][key] for key in ("mfs", "ttm", "pfs"))
c, it, na, ip = (v["cn2018"], v["final"]["os_itt"], v["final"]["os_naive_censoring"], v["final"]["os_ipcw"])
d0, d1 = v["first"]["death_without_metastasis_in_mfs"]
r = v["final"]
def D(x):
    return Decimal(str(x))
def fmt_rate(x, n):
    return (Decimal(100) * x / n).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
def fingerprint(row):
    return (tuple(row["med"]), row["hr"], tuple(row["ci"]))
def contrast(row):
    x, y = row["med"]
    return D(x) - D(y)

assert a + b == 1207
assert tuple(x + z for x,z in zip(t["events"], (d0,d1))) == tuple(m["events"])
assert [sum(x["events"]) for x in [m, t, p]] == [378, 366, 404]
assert fingerprint(c["mfs_as_primary"]) == fingerprint(m)
assert fingerprint(c["mfs_as_secondary"]) == fingerprint(c["pfs_as_secondary"]) == fingerprint(p)
assert fingerprint(m) != fingerprint(p)
assert contrast(p) - contrast(m) == Decimal("1.5")
assert fingerprint(c["psa_progression_row"]) == fingerprint(c["cytotoxicity_row"])
assert fingerprint(c["psa_progression_row"]) != fingerprint(v["first"]["psa_progression"])
assert c["initial_bicr_labeled_y"] == v["first"]["first_diagnosis_to_randomization_y"]
assert v["first"]["first_diagnosis_available"] == [806, 400]
assert D(v["first"]["factp_change"][1]["se"]) - D(c["factp_change"][1]["se"]) == Decimal("0.97")

x, y = c["psa_response"]["counts"]
displayed = c["psa_response"]["percentage"]
for k, n, lab in zip((x,y),(a,b),displayed):
    assert [j for j in range(n + 1) if fmt_rate(j,n) == D(lab)] == [k]
rr = (x/a)/(y/b)
log_se = sqrt(1/x - 1/a + 1/y - 1/b)
z = NormalDist().inv_cdf(.975)
ci = (rr*exp(-z*log_se),rr*exp(z*log_se))
assert isclose(rr,39.96732837055418)
assert round(rr) == v["first"]["psa_response"]["ratio"]
assert round(ci[0], 6) == 20.940619 and round(ci[1], 6) == 76.281763

deaths = sum(r["deaths"])
assert (deaths, deaths + r["censored_no_event"]) == (428, a+b)
assert r["planned_deaths"] == 427
assert na["med"] == ip["med"] == [73.9,52.8]
assert it["p"] < it["p_boundary"]
assert na["nominal_p"] != ip["nominal_p"]
assert it["placebo_6y_pct"] - na["km6y_pct"][1] == 6
assert v["propagated_os"]["caca_cn6y_pair"] == na["km6y_pct"]
for name in ("cn2026","caca2024","econ2026"):
    xx, yy = (D(x) for x in v["propagated_os"][name])
    assert (xx, yy) == (Decimal("73.9"),Decimal("59.0"))
    assert (xx-yy)-contrast(it) == Decimal(".9")

print(f"First lock events MFS/TTM/PFS: {sum(m['events'])}/{sum(t['events'])}/{sum(p['events'])}")
print(f"Published medians contrast, month: MFS {contrast(m)}, PFS {contrast(p)}; relabeled difference {contrast(p)-contrast(m)}")
print(f"PSA response: {fmt_rate(x,a)}% / {fmt_rate(y,b)}%; crude RR {rr:.9f}, unstratified Wald {ci[0]:.6f} to {ci[1]:.6f}")
print(f"OS deaths {deaths}, crossing participants {r['crossover'][1]}/{b} ({r['crossover'][1]/b:.6%})")
print(f"OS contrasts, month: final ITT {contrast(it)}, crossover censoring {contrast(na)}, propagation {D(73.9)-D(59.0)}")
print("Confirmed both lineages, label controls and count/rounding checks.")
