#!/usr/bin/env python3
"""Offline audit of published aggregate counts; see report-zh.md for scope."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from pathlib import Path
import sys


def pct_count(n, total, digits=2):
    return pct_fraction(Fraction(n, total), digits)


def pct_fraction(value, digits=2):
    x = Decimal(value.numerator) * 100 / Decimal(value.denominator)
    return x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)


def pair(counts, denominators, digits=0):
    return [pct_count(n, d, digits) for n, d in zip(counts, denominators)]


def decs(numbers):
    return [Decimal(str(x)) for x in numbers]


def fmtrow(x):
    return "/".join(str(y) for y in x)


def main(e):
    k = e["kar1"]
    q, c = k["source"], k["cmj"]
    n = q["treated"]
    assert q["enrolled"] == 140 and n == 128
    assert q["trial"] != c["printed_trial"]
    assert [pct_count(q[key], n, 0) for key in ("orr_n", "at_least_cr_n")] == decs(
        [c["orr_pct"], c["at_least_cr_pct"]]
    )
    assert all(q[key] == c[key] for key in ("follow_up_m", "pfs_m", "os_m"))
    rates1 = [pct_count(q[key], n) for key in
              ("all_ae_grade_3_or_4_n", "crs_grade_ge_3_n", "neuro_grade_3_n")]
    assert rates1 == decs([99.22, 5.47, 3.13])
    print(f"KarMMa: enrolled={q['enrolled']}; treated={n}; "
          f"ORR={pct_count(q['orr_n'], n)}%; >=CR={pct_count(q['at_least_cr_n'], n)}%; "
          f"grade 3/4 all-AE / grade >=3 CRS / grade 3 neurotoxicity = {fmtrow(rates1)}%")

    c1 = e["c1"]
    q, c = c1["source"], c1["cmj"]
    n = q["treated"]
    crs_hi = q["crs_grade_3_or_4_n"] + q["crs_grade_5_n"]
    assert c["crs_any_pct"] == q["crs_any_n"] == 92
    assert pct_count(q["crs_any_n"], n, 0) == 95
    assert pct_count(crs_hi, n, 0) == 5
    assert c["crs_grade_ge_3_pct"] == q["neuro_grade_3_or_4_pct"] == 9
    assert pct_count(q["neuro_any_n"], n, 0) == c["neuro_any_pct"] == 21
    print(f"CARTITUDE-1: any CRS={q['crs_any_n']}/{n}={pct_count(q['crs_any_n'], n)}%; "
          f"grade 3/4={q['crs_grade_3_or_4_n']}; grade 5={q['crs_grade_5_n']}; "
          f"grade >=3={crs_hi}/{n}={pct_count(crs_hi, n)}%; any neurotoxicity={pct_count(q['neuro_any_n'], n)}%")

    c4 = e["c4"]
    co = c4["cmj"]
    r, sr = c4["randomized_itt"], c4["received_intended_study_therapy"]
    ever = sr[0] + c4["received_cilta_later"]
    assert ever + c4["never_received_cilta"] == r[0] == co["cilta_received_as_printed"]
    assert c4["itt_orr_n"][0] == sr[0] and sr[1] == r[0]
    assert pair(c4["itt_orr_n"], r, 1) == decs(co["orr_pct"])
    crs = c4["cilta_as_treated_crs_grade_3_or_4_n"]["integer_from_rate"]
    assert [i for i in range(sr[0]+1) if pct_count(i, sr[0], 1) == Decimal("1.1")] == [crs]
    print(f"CARTITUDE-4: randomized {fmtrow(r)}; intended treated {fmtrow(sr)}; "
          f"ever cilta={ever}; zero cilta={c4['never_received_cilta']}; "
          f"ITT ORR={fmtrow(pair(c4['itt_orr_n'], r, 1))}%; as-treated grade 3/4 CRS={crs}/{sr[0]}")

    f = c4["fda"]
    for d in (f["brief"], f["review"]):
        for i, ni in enumerate(r):
            assert d["progression"][i] + d["death"][i] == d["events"][i]
            assert d["events"][i] + d["censored"][i] == ni
    assert f["review"]["events"] == f["table8"]["events"]
    assert sum(f["brief"]["events"]) == f["text_event_count_for_interim"] == 187
    assert sum(f["review"]["events"]) == 184
    delta = [f["review"][key][1] - f["brief"][key][1] for key in
             ("progression", "death", "events", "censored")]
    assert delta == [-2, -1, -3, 3]
    print("FDA CARTITUDE-4 control: committee 118+4=122 with 89 censored; "
          "review 116+3=119 with 92 censored; same N=211; event totals 187 vs 184")

    k3 = e["kar3"]
    a, b = k3["randomized_itt"]
    x, y = k3["first_9m_deaths"]
    u, v = k3["first_9m_deaths_before_intended_therapy"]
    total = Fraction(x, a) - Fraction(y, b)
    pre = Fraction(u, a) - Fraction(v, b)
    others = Fraction(x-u, a) - Fraction(y-v, b)
    assert total == pre + others
    rates = [pct_fraction(i) for i in (total, pre, others)]
    assert rates == decs([6.35, 7.87, -1.52])
    print(f"KarMMa-3 fixed-nine-month count difference (pp): "
          f"total={rates[0]}; before intended treatment={rates[1]}; remainder={rates[2]}")

    t = e["tour"]
    overall = [pair(ns, t["overall_n"]) for ns in t["overall_orr_vgpr_cr_n"]]
    prior1 = [pair(ns, t["one_prior_n"]) for ns in t["one_prior_orr_vgpr_cr_n"]]
    assert overall == [decs(x) for x in t["cn_cells_orr_vgpr_cr_pct"]]
    assert all(a != b for row_a, row_b in zip(overall, prior1) for a, b in zip(row_a, row_b))
    print("TOURMALINE-MM1 ORR / >=VGPR / >=CR: overall " +
          ", ".join(fmtrow(x) for x in overall) + "%; one prior therapy " +
          ", ".join(fmtrow(x) for x in prior1) + "%")


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        main(json.load(sys.stdin))
    else:
        main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
