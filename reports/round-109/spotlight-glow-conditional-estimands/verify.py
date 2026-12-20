#!/usr/bin/env python3
"""Reproduce the public-aggregate checks; standard library only, no network."""
from decimal import Decimal as D, ROUND_HALF_UP
from json import loads
from math import comb, isclose
from pathlib import Path

data = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pct(n, d):
    return D(n) * 100 / D(d)


def rounded(x, places=2):
    return str(D(str(x)).quantize(D(10) ** (-places), rounding=ROUND_HALF_UP))


def compare_ci(value, ci):
    return ci[0] <= value <= ci[1]


def exact_ci(x, n, alpha=0.05):
    """Invert the two one-sided binomial tails (Clopper–Pearson)."""
    def invert(ks, increasing):
        lo, hi = 0.0, 1.0
        coeffs = [(k, comb(n, k)) for k in ks]
        for _ in range(65):
            mid = (lo + hi) / 2
            tail = sum(c * mid**k * (1 - mid)**(n - k) for k, c in coeffs)
            if (tail < alpha / 2) == increasing:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    return (invert(range(x, n + 1), True) if x else 0.0,
            invert(range(x + 1), False) if x < n else 1.0)


def verify_cco():
    tr = data["trials"]
    cco = data["cco_fields"]
    spot, glow = tr["SPOTLIGHT"], tr["GLOW"]
    assert round(spot["os_p"], 3) == cco["SPOTLIGHT"]["os_p_text"]
    assert round(spot["pfs_p"], 3) == cco["SPOTLIGHT"]["pfs_p_text"]
    assert spot["pfs_hr"] == cco["SPOTLIGHT"]["pfs_hr_text"]
    assert round(glow["pfs_hr"], 2) == cco["GLOW"]["pfs_hr_text"]
    assert cco["SPOTLIGHT"]["os_ci_text"] == spot["os_ci"]
    assert not compare_ci(cco["SPOTLIGHT"]["os_hr_text"], spot["os_ci"])
    assert compare_ci(spot["os_hr"], spot["os_ci"])
    print("SPOTLIGHT OS HR review / original, common CI:",
          cco["SPOTLIGHT"]["os_hr_text"], spot["os_hr"], spot["os_ci"])
    itt, measurable = glow["itt_response"], glow["measurable_response"]
    for label, row in [("ITT", itt), ("measurable", measurable)]:
        print("GLOW", label)
        for x, n, ci in zip(row["numerators"], row["denominators"], row["ci_pct"]):
            calc = [rounded(v * 100) for v in exact_ci(x, n)]
            assert calc == [rounded(v) for v in ci], (x, n, calc, ci)
            print(f"  {x}/{n} = {rounded(pct(x, n))}% [{', '.join(calc)}]")
    ci = cco["GLOW"]["orr_ci_text"]
    assert not compare_ci(cco["GLOW"]["orr_text"][0], ci[0])
    assert cco["GLOW"]["orr_text"][1] == float(rounded(pct(102, 253), 1))
    assert cco["GLOW"]["orr_table2"] == [
        float(rounded(pct(x, n), 1))
        for x, n in zip(measurable["numerators"], measurable["denominators"])
    ]
    diff = pct(108, 254) - pct(102, 253)
    print("GLOW crude difference, original / review [percentage points]:",
          rounded(diff), rounded(D("52.5") - D("40.3"), 1))
    print("GLOW screened biomarker-eligible / randomized:",
          glow["screening_cldn_positive_her2_negative"], sum(glow["randomized"]))
    assert glow["screening_cldn_positive_her2_negative"] == cco["GLOW"]["enrolled_text"]
    assert sum(glow["randomized"]) == cco["GLOW"]["randomized_table2"] == 507
    assert sum(spot["randomized"]) == cco["SPOTLIGHT"]["randomized_table2"] == 565


def verify_censoring():
    p = data["pooled"]
    a, b = p["primary_final"], p["posthoc_censoring"]
    assert p["randomized"] == b["pfs_n0"] == b["os_n0"] == [537, 535]
    assert [sum(t["randomized"][i] for t in data["trials"].values())
            for i in range(2)] == p["randomized"]
    ar, ac = a["os_median"]
    br, bc = b["os_median"]
    assert p["interview_median_os_treatment_pre_post_months"] == [ac, br]
    assert all(isclose(i, j) for i, j in zip(
        [ar - ac, br - bc, br - ar, bc - ac], [2.7, 4.2, 1.5, 0.0]
    ))
    print("Trigger-rule count by arm:",
          [(x, n, rounded(pct(x, n))) for x, n in zip(p["censored_rule_counts"], p["randomized"])])
    print(f"Median OS arm gap: {ar-ac:.1f} -> {br-bc:.1f}; "
          f"within arm change: {br-ar:.1f} / {bc-ac:.1f} months")
    for endpoint in ("os", "pfs"):
        k = f"{endpoint}_events"
        net = [i - j for i, j in zip(a[k], b[k])]
        assert net == {"os": [41, 3], "pfs": [25, 2]}[endpoint]
        print(f"{endpoint.upper()} event arithmetic: {a[k]} -> {b[k]} = {net} fewer")
    print("PFS censoring HR, figure and text CIs:", b["pfs_hr"],
          b["pfs_hr_ci_figure2A"], b["pfs_hr_ci_text"])


def verify_conditioning():
    f = data["first_infusion"]
    v = f["experienced_vomiting"]
    nv = f["n"] - v
    tnv, tv = f["triplet_no_vomiting_n"], f["triplet_vomiting_n"]
    t = f["triplet_n"]
    assert tnv + tv == f["triplet_nausea_n"] + f["triplet_no_nausea_n"] == t
    assert [float(rounded(pct(x, t), 1)) for x in (tnv, tv)] == f["abstract_printed_higher_use_pct"]
    matrix = [[tnv, nv - tnv], [tv, v - tv]]
    assert matrix == [[73, 239], [24, 193]]
    print("Table 1 matrix [rows: no vomiting/vomiting; columns: triplet/other]:", matrix)
    print("P(triplet | no vomiting), P(triplet | vomiting) [%]:",
          rounded(pct(tnv, nv)), rounded(pct(tv, v)))
    print("Percentage-point gap of conditional rates / within-triplet composition:",
          rounded(pct(tnv, nv) - pct(tv, v)), rounded(pct(tnv - tv, t)))


def verify_cps():
    rows = []
    for name, trial in data["trials"].items():
        n = sum(trial["randomized"])
        low, tested = trial["cps_lt_5"]
        high, tested_high = trial["cps_ge_5"]
        assert (high + low == tested == tested_high
                and trial["cps_lt_5"] == data["cco_fields"]["cps_table1_low"][name])
        rows.append((name, n, low, tested))
    baseline = tuple(sum(r[i] for r in rows) for i in range(1, 4))
    assert baseline == (1072, 495, 599)
    for name, n, low, tested in rows + [("combined", *baseline)]:
        m = n - tested
        upper = low + m
        span = (rounded(pct(low, n)), rounded(pct(upper, n)))
        print(f"{name}: low CPS {low}/{tested} = {rounded(pct(low, tested))}%; "
              f"missing={m}; ITT range {low}/{n} to {upper}/{n} = {span}%")
    assert span == ("46.18", "90.30") and m == 473


if __name__ == "__main__":
    verify_cco()
    verify_censoring()
    verify_conditioning()
    verify_cps()
