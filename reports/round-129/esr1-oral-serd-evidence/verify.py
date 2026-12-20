#!/usr/bin/env python3
"""Offline check of published aggregate claims in evidence.json."""
import json
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path


def pct(k, n):
    return 100 * D(k) / D(n)


def nearest_percent(x):
    return int(x.quantize(D(1), rounding=ROUND_HALF_UP))


def verify(e):
    g = e["ember3_china_isr"]
    all_n, any_n = g["fulvestrant_all"], g["reported_any_isr"]
    rows = g["histogram"]
    assert sum(x["counts"] for x in rows) == any_n
    assert any_n + g["reported_no_isr"] == all_n
    assert g["china_from_global"] + g["china_expansion"] == sum(g["randomized_A_B_C"])
    assert [nearest_percent(pct(r["counts"], all_n)) for r in rows] == [r["printed_pct"] for r in rows]
    assert g["body_upper_bins_pct"] == [r["printed_pct"] for r in rows[-2:]]
    high = min(int(D(100 * r["counts"]) / (D(r["printed_pct"]) - D("0.5"))) for r in rows[-2:])
    candidates = [n for n in range(max(r["counts"] for r in rows), high + 1)
                  if all(nearest_percent(pct(r["counts"], n)) == r["printed_pct"] for r in rows[-2:])]
    assert candidates == [all_n]
    assert all(nearest_percent(pct(k, any_n)) != 21 for k in range(any_n + 1))
    for row in rows:
        k = row["counts"]
        print(f'ISR {row["bin"]}: {k}/{all_n}={pct(k, all_n):.6f}%; {k}/{any_n}={pct(k, any_n):.6f}%')
    top = sum(r["counts"] for r in rows[-2:])
    assert nearest_percent(pct(top, all_n)) == g["discussion_pct"]
    print(f"ISR common denominator {candidates[0]}; top two: {pct(top, all_n):.6f}% vs {pct(top, any_n):.6f}%")

    s = e["safir02_pooled"]
    assert sum(s["randomized"]) == 238 and sum(s["ESCAT_I_II"]) == 115
    assert s["original_order"] == s["textual_order_cn"][::-1]
    target, chemo = map(D, s["median_pfs_months_ESCAT_I_II"])
    lo, hi = map(D, s["CI90"])
    print(f"SAFIR02 median gap {target-chemo} months; reversed HR {1/D(s['HR']):.6f} [{1/hi:.6f}, {1/lo:.6f}]")

    m = e["emerald"]
    total = sum(m["randomized"])
    assert total == 477 and m["esr1m_randomized"] == 228
    print(f'EMERALD prior two lines: {m["prior_two_ET"]}/{total}={pct(m["prior_two_ET"], total):.6f}%')

    p = e["ember3_primary"]
    assert sum(p["randomized_A_B_C"]) == 874
    comparisons = p["comparisons"]
    assert [r["pair"] for r in comparisons if r["class"] == "primary"] == ["A:B", "A:B", "C:A"]
    i = e["ember3_final_esr1m_OS"]
    assert comparisons[0]["n"] == i["n"] and sum(i["deaths"]) == 155
    assert sum(comparisons[2]["n"]) == 426
    assert comparisons[3]["pair"] == "C:B" and D(comparisons[3]["HR_CI"][2]) < 1
    locations = i["median_OS_by_location"]
    assert locations["table_2"] == locations["abstract"] == locations["discussion"]
    a, b = map(D, locations["results_paragraph"])
    headline_b = D(locations["abstract"][1])
    step = D("0.05")
    true_diff_min, true_diff_max = a-b-2*step, a-b+2*step
    displayed_diff = D(i["displayed_diff_months"])
    joint_lo, joint_hi = max(true_diff_min, displayed_diff-step), min(true_diff_max, displayed_diff+step)
    assert joint_lo < joint_hi and b-headline_b == D("0.1")
    nominal, boundary = D(i["investigator_presentation_nominal_P"]), D(i["two_sided_threshold"])
    assert nominal < D("0.05") and nominal > boundary
    print(f"EMBER-3 final SOC median {headline_b} vs {b}; compatible unrounded difference [{joint_lo}, {joint_hi})")
    print(f"EMBER-3 final nominal P / allocated boundary = {nominal/boundary:.6f}")


if __name__ == "__main__":
    verify(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
