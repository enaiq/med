#!/usr/bin/env python3
"""Recompute public aggregate provenance checks. Standard library; offline."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from pathlib import Path
import sys


def pct(num, denom):
    return Fraction(100 * num, denom)


def display(value, model):
    return str((Decimal(value.numerator) / Decimal(value.denominator)).quantize(
        Decimal(model), rounding=ROUND_HALF_UP))


def half_unit(literal):
    decimal_places = len(literal.split(".")[1]) if "." in literal else 0
    return Fraction(1, 2 * 10 ** decimal_places)


def interval(literal):
    point = Fraction(literal)
    half = half_unit(literal)
    return point - half, point + half


def separate(a, b):
    al, au = interval(a)
    bl, bu = interval(b)
    return au < bl or bu < al


def interval_width(lower, upper):
    return Fraction(upper) - Fraction(lower)


def main(e):
    labels = e["endpoint_labels"]
    assert set(labels["xie_fresco2_primary"]) - set(labels["randomized_fresco2_primary"]) == {"PFS"}
    assert labels["FDA_fresco2_key_secondary"] == ["PFS"]
    f2 = e["cohorts"]["fresco2"]
    pe = f2["pfs_event_breakdown"]
    assert [a + b for a, b in zip(pe["progression"], pe["death"])] == pe["total"]
    assert sum(pe["total"]) == 605 and sum(f2["os_deaths"]) == 490
    assert sum(f2["prior_ftd_only_regorafenib_only_both"]) == sum(f2["randomized"]) == 691
    print("FRESCO-2: PFS event accounting", pe["total"], "sum", sum(pe["total"]))

    safety = e["safety_ema_table29"]
    d = safety["n"]
    for key, row in safety.items():
        if not isinstance(row, dict):
            continue
        computed = [display(pct(i, j), s) for i, j, s in zip(row["n"], d, row["printed_pct"])]
        assert computed == row["printed_pct"], (key, computed)
        print(key, *computed)
    xie = e["domestic_claims"]["xie_fresco2_serious_percent"]["n_displayed"]
    assert xie == [display(pct(n, total), form)
                   for n, total, form in zip(safety["grade_ge3_TEAE"]["n"][2:], d[2:], xie)]
    bounds = [pct(serious, total) for serious, total in zip(safety["any_serious_TEAE"]["n"][2:], d[2:])]
    excess = [interval(x)[0] - bound for x, bound in zip(xie, bounds)]
    assert all(x > 0 for x in excess)
    print("FRESCO-2: quoted integer-percent lower bound minus any-serious ceiling (pp)",
          *[f"{float(x):.6f}" for x in excess])
    sun = e["domestic_claims"]["sun_fresco_all_TEAE_claim"]
    assert sun["n"] == safety["any_related_TEAE"]["n"][:2]
    assert sun["pct"] == safety["any_related_TEAE"]["printed_pct"][:2]
    extra = [a - b for a,b in zip(safety["any_TEAE"]["n"][:2], sun["n"])]
    assert extra == [8, 24]
    print("FRESCO: all TEAE minus TRAE (participants, pp)", extra,
          *[f"{float(pct(a,b)):.6f}" for a,b in zip(extra,d[:2])])

    outside = []
    for r in e["fresco_median_intervals"]:
        outside.append([separate(x, j) for x, j in zip(r["xie"], r["jama"])])
        if "fda_snapshot" in r:
            assert [display(Fraction(j), f) for j, f in zip(r["jama"], r["fda_snapshot"])] == r["fda_snapshot"]
    assert outside == [[True, True], [True, True], [True, False], [False, True]]
    p = e["fresco_median_intervals"][3]
    xlo, xhi = p["xie"]
    jlo, jhi = p["jama"]
    x_width = interval_width(xlo, xhi)
    j_width = interval_width(jlo, jhi)
    lower_ratio = (x_width-half_unit(xlo)-half_unit(xhi))/(j_width+half_unit(jlo)+half_unit(jhi))
    assert (x_width, j_width, lower_ratio) == (Fraction("0.95"), Fraction("0.03"), Fraction("23.5"))
    print("FRESCO: nonoverlapping display bands by row", outside,
          "placebo PFS widths/ratio/bound", float(x_width), float(j_width),
          f"{float(x_width/j_width):.6f}", float(lower_ratio))

    dom = e["domestic_claims"]
    assert Fraction(dom["fresco_P_printed_in_sun"]) > Fraction(dom["jama_nominal_alpha"])
    assert sum(dom["fresco_prior_vegf"]) == 125 and sum(dom["fresco_prior_egfr"]) == 59
    assert dom["sun_fresco_labels"]["excluded"][0] in dom["sun_fresco_labels"]["allowed"]
    print("FRESCO: prior VEGF and EGFR/416 (%)", *[f"{float(pct(sum(dom[x]),416)):.6f}"
          for x in ("fresco_prior_vegf", "fresco_prior_egfr")])

    phase2 = e["phase2_AE_interruption"]
    a, b = phase2["original_and_sun_treatment"], phase2["original_control"]
    assert display(pct(a["events"], a["n"]), a["printed_pct"]) == "31.9"
    assert display(pct(b["events"], b["n"]), b["printed_pct"]) == b["printed_pct"]
    candidates = [i for i in range(a["n"] + 1)
                  if display(pct(i, a["n"]), a["printed_pct"]) == a["printed_pct"]]
    low_pct, high_pct = interval(a["printed_pct"])
    lo_d, hi_d = Fraction(100*a["events"])/high_pct, Fraction(100*a["events"])/low_pct
    possible_n = [n for n in range(lo_d.numerator//lo_d.denominator + 1,
                                   hi_d.numerator//hi_d.denominator + 1)]
    assert candidates == [16] and possible_n == []
    print("Phase II: 15/47", f"{float(pct(15,47)):.6f}", "conditional numerator", candidates,
          "real denominator interval", f"({float(lo_d):.6f}, {float(hi_d):.6f}]", "integers", possible_n)
    print("OK: independent on-page aggregate checks")


if __name__ == "__main__":
    raw = sys.stdin.read() if sys.argv[1:] == ["--stdin"] else Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
    main(json.loads(raw))
