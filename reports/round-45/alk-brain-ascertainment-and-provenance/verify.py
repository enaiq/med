#!/usr/bin/env python3
"""Reproduce aggregate arithmetic checks in the R45 ALK evidence audit.

Usage: python3 verify.py [--source SOURCE_KEY=LOCAL_FILE ...]
Omitted published risk-table cells are not imputed. No participant data.
"""
import argparse
from fractions import Fraction
import hashlib
import json
from itertools import product
from math import comb, erfc, exp, isclose, log, sqrt
from pathlib import Path
from statistics import NormalDist


def root(f, target, increasing):
    lo, hi = 0.0, 1.0
    for _ in range(80):
        m = (lo + hi) / 2.0
        if (f(m) < target) == increasing:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2.0


def cp95(x, n):
    def prob(k, p):
        return comb(n, k) * p**k * (1 - p)**(n - k)
    lo = root(lambda p: sum(prob(k, p) for k in range(x, n + 1)),
              .025, True) if x else 0.0
    hi = root(lambda p: sum(prob(k, p) for k in range(x + 1)),
              .025, False) if x < n else 1.0
    return lo, hi


def fisher2(active, control):
    x, n = active
    y, m = control
    k = x + y
    den = comb(n + m, k)
    weights = [comb(n, s) * comb(m, k - s)
               for s in range(max(0, k - m), min(k, n) + 1)]
    odds = comb(n, x) * comb(m, y)
    return Fraction(sum(w for w in weights if w <= odds), den)


def fmt_binom(row):
    x, n = row
    lo, hi = cp95(x, n)
    return f"{x}/{n} = {100*x/n:.4f}% ({100*lo:.4f}%, {100*hi:.4f}%)"


def rounded_pcts(row):
    x, n = row
    return [round(100*v) for v in (x / n, *cp95(x, n))]


def cmh_splits(active, control):
    """All exchange-distinct splits of published margins; no patient inputs."""
    x, n = active
    y, m = control
    total = (x, n - x, y, m - y)
    for u in product(*(range(z + 1) for z in total)):
        v = tuple(z - a for z, a in zip(total, u))
        if u > v:
            continue
        R = S = score = var = sum_pr = sum_ps_qr = sum_qs = 0.0
        for a, b, c, d in (u, v):
            k = a + b + c + d
            if k < 2:
                continue
            r, s = a * d / k, b * c / k
            p, q = (a + d) / k, (b + c) / k
            R += r
            S += s
            sum_pr += p * r
            sum_ps_qr += p * s + q * r
            sum_qs += q * s
            score += a - (a + b) * (a + c) / k
            var += (a + b) * (c + d) * (a + c) * (b + d) / (k*k*(k - 1))
        if min(R, S, var) <= 0:
            continue
        odds = R / S
        p = erfc(abs(score) / sqrt(2 * var))
        pcc = erfc(max(0, abs(score) - .5) / sqrt(2 * var))
        rbg = sum_pr/(2*R*R) + sum_ps_qr/(2*R*S) + sum_qs/(2*S*S)
        z = NormalDist().inv_cdf(.975) * sqrt(rbg)
        yield odds, p, pcc, (exp(log(odds)-z), exp(log(odds)+z))


def compare_cmh(mh, run, key):
    sims = list(cmh_splits(run["active"], run["control"]))
    odds_match = [item for item in sims if round(item[0], 2) == 11.67]
    joint = [item for item in odds_match if round(item[1], 4) == .0014]
    joint_cc = [item for item in odds_match if round(item[2], 4) == .0014]
    n = tuple(map(len, (sims, odds_match, joint, joint_cc)))
    assert n == tuple(mh[q] for q in ("n_eligible", "n_round_or_11_67",
                                       "n_joint_uncorrected", "n_joint_corrected"))
    print(f"ALTA-1L {key} CMH eligible/OR/OR+P/OR+corrected P: {n}")
    if joint:
        (odds, p, _, ci), = joint
        assert isclose(odds, mh["point_or"]) and isclose(p, mh["p"])
        assert all(isclose(x, y) for x, y in zip(ci, mh["ci"]))
        print(f"Compatible table only (not actual strata): OR={odds:.9f}, "
              f"p={p:.9f}, 95% RBG CI {ci[0]:.9f}–{ci[1]:.9f}.")


def audit(j):
    g, a, c, s = (j[k] for k in ("guide", "alta", "crown", "alesia"))
    gf = g["alta_single_cell"]
    for k in ("first", "second"):
        q = a[k]
        assert rounded_pcts(q["active"]) == q["active_rounded"]
        assert rounded_pcts(q["control"]) == q["control_rounded"]
        print(f"ALTA-1L {k}, {q['cutoff']}: {fmt_binom(q['active'])}; "
              f"{fmt_binom(q['control'])}; unstratified Fisher "
              f"p={float(fisher2(q['active'], q['control'])):.9f}")
        compare_cmh(a["cmh_public_margin_compatible"][k], q, k)
    f, n = a["first"], a["second"]
    assert gf["control"] == f["control"] and gf["control"] != n["control"]
    assert [gf["control_percent"], *gf["control_ci_pct"]] == f["control_rounded"]
    assert gf["or"] == n["or_ci"][0] and gf["p"] == n["p"]
    assert gf["p"] != f["same_cutoff_original_conference_p"]
    print("ALTA-1L guide cells split exactly between the two original reads.")

    t, v, i = g["crown_table"], c["five_year"], c["initial"]
    assert t["any_baseline_brain_count"] == sum(i["any"]) == 78
    assert t["measurable_baseline_brain_count"] == sum(i["measurable"]) == 30
    assert sum(v["any"]) == 73 and sum(v["measurable"]) == 18
    assert [t["active_iorr"], t["control_iorr"]] == [
        [r, n] for r, n in zip(v["measurable_response"], v["measurable"])]
    assert [round(100 * sum(outcomes) / n) for outcomes, n in
            zip(v["measurable_cr_pr_sd"], v["measurable"])] == t["dcr"]
    for mode in ("measurable", "any"):
        for ver in (i, v):
            print(f"CROWN {ver['assessor']} {mode}: " +
                  "; ".join(fmt_binom(x) for x in
                            zip(ver[mode + "_response"], ver[mode])))
    A, B, C = [v["risk"][k] for k in "ABC"]
    n_ticks = 0
    for idx in range(len(v["risk_times_months"])):
        children = (B["active"][idx], B["control"][idx],
                    C["active"][idx], C["control"][idx])
        if None in children:
            continue
        assert A["active"][idx] == children[0] + children[2]
        assert A["control"][idx] == children[1] + children[3]
        n_ticks += 1
    assert n_ticks == 20
    assert A["events"] == [x + y for x, y in zip(B["events"], C["events"])]
    assert all([x["active"][0], x["control"][0]] == ref
               for x, ref in zip([A, B], [c["all_randomized"], v["any"]]))
    assert g["crown_text"]["control_ic_ttp_median_months"] == A["median_months"][1]
    assert g["crown_text"]["ic_ttp_hr"] == A["hr_ci"] != B["hr_ci"]
    diff = A["median_months"][1] - B["median_months"][1]
    assert isclose(diff, 9.2)
    print(f"CROWN: each arm closes at {n_ticks} printed risk ticks (0–76 months); "
          f"event totals close; A–B control median difference {diff:.1f} months.")
    print("ALESIA first baseline CNS response: " +
          "; ".join(fmt_binom(x) for x in s["initial"]["baseline_cns_response"]))
    for key, xy in s["five_year"]["figure_3_cif_60month_percent"].items():
        print(f"ALESIA 60-month {key} CNS first-event CIF: "
              f"{xy[0]:.1f}%, {xy[1]:.1f}% (difference {xy[1]-xy[0]:.1f} pp).")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", action="append", default=[], metavar="KEY=FILE")
    args = p.parse_args()
    j = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    audit(j)
    for match in args.source:
        key, filename = match.split("=", maxsplit=1)
        b = Path(filename).read_bytes()
        entry = j["sources"][key]
        assert len(b) == entry["bytes"] and hashlib.sha256(b).hexdigest() == entry["sha256"], key
        print(f"Source bytes and SHA-256 match: {key}")


if __name__ == "__main__":
    main()
