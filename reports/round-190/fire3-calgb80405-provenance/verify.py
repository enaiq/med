#!/usr/bin/env python3
"""Compare public aggregate labels, rounding bounds and exact-table tests."""

from decimal import Decimal as D
from fractions import Fraction
from math import comb
import json
from pathlib import Path


def rounding(n, q):
    # q is the percentage printed in tenths of a percent.
    lo, hi = (2*q-1)*n, (2*q+1)*n
    xs = [x for x in range(n+1) if lo <= 2000*x < hi]
    return [str(D(k)/D(2000)) for k in (lo, hi)], xs


def fisher(arm, yes):
    m, n = arm
    a, b = yes
    k = a+b
    weights = {i: comb(m, i)*comb(n, k-i) for i in range(max(0,k-n), min(k,m)+1)}
    tot = sum(weights.values())
    p1 = Fraction(sum(v for i,v in weights.items() if i >= a), tot)
    p2 = Fraction(sum(v for v in weights.values() if v <= weights[a]), tot)
    return [round(float(x), 12) for x in (p1,p2)]


def main():
    d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    fe, f1, fl, fc, c = [d[x] for x in ("fire_early", "fire_first_ORR", "fire_late_extension", "fire_central", "calgb")]
    assert sum(fe["n"]) == 342 and fe["wjg_printed_PFS"] == fe["pfs_cet_bev"][1]
    assert D(fe["pfs_cet_bev"][0]) - D(fe["wjg_printed_PFS"]) == D(".2")
    assert sum(c["arms"]) == sum(c["prepost_analysis"]) == 1137

    win = [rounding(n,q) for n,q in zip(c["gx18_orr_nominal_n"],c["gx18_orr_tenths_of_percent"])]
    assert all(not xs for _,xs in win)
    ext = [rounding(n,q)[1] for n,q in zip(fl["arms"],fl["orr_displayed_tenths_of_percent"])]
    assert ext == [[130],[118]]
    table_results = [
        fisher(f1["arms"], f1["yes"]),
        fisher(fl["arms"], [a[0] for a in ext]),
        fisher(fc["arms"], fc["yes"])
    ]
    assert round(table_results[0][0],2) == round(table_results[1][1],2) == .18
    assert round(table_results[2][1],4) == .0029
    print(json.dumps({
        "fire_early_RAS_n":sum(fe["n"]),
        "fire_early_PFS_month_gap_to_WJG_cet_label":"0.2",
        "fire_expanded_n":sum(fl["arms"]),
        "fire_central_review_n":sum(fc["arms"]),
        "calgb_early_analysis_n":sum(c["arms"]),
        "calgb_wjg_cet_n_gap_to_LBA3_randomized_arm":c["arms"][0]-c["wjg_cet_row_n"],
        "calgb_four_nominal_orr_numerator_windows":win,
        "fire_expanded_integer_orr_numerators":ext,
        "fisher_one_sided_upper_then_two_sided":[
            {"study_row":"FIRE-3 first ORR", "P":table_results[0]},
            {"study_row":"FIRE-3 complete extended ORR", "P":table_results[1]},
            {"study_row":"FIRE-3 central review ORR", "P":table_results[2]}]
    }, indent=2))


if __name__ == "__main__":
    main()
