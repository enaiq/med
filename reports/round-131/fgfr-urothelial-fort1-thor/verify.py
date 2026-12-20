#!/usr/bin/env python3
"""Reproduce the published aggregate checks without network access."""
import json
import math
from pathlib import Path
from statistics import NormalDist


def pct(a, b):
    return 100.0 * a / b


def near(a, b, places=1):
    return round(a, places) == round(b, places)


def range_rr(a, n, c, m):
    rr = (a / n) / (c / m)
    se = math.sqrt(1 / a - 1 / n + 1 / c - 1 / m)
    z = NormalDist().inv_cdf(.975)
    return rr, math.exp(math.log(rr) - z * se), math.exp(math.log(rr) + z * se)


def main(e):
    f = e["fort_1"]
    assert f["ccoj_table_pfs_months"] == f["ccoj_table_dor_months"] == f["jco_dor_months"] == f["registry_dor_months"]
    assert f["jco_figure1b_pfs_months"] == f["registry_pfs_months"]
    assert all(printed != original for printed, original in zip(f["ccoj_table_pfs_months"], f["registry_pfs_months"]))
    assert f["ccoj_table_pfs_hr"] == f["jco_figure1b_pfs_hr"]
    assert f["ccoj_table_pfs_ci95"] == f["jco_figure1b_pfs_ci95"]
    assert f["ccoj_table_pfs_p"] == f["jco_figure1b_pfs_one_sided_p"]
    differences = [round(x-y, 1) for x, y in zip(f["ccoj_table_pfs_months"], f["registry_pfs_months"])]
    profiles = f["jco_table1_pik3ca_ras_arm_counts"]
    total = sum(f["randomized"])
    assert [sum(x) for x in profiles] == f["randomized"]
    totals = list(map(sum, zip(*profiles)))
    assert totals == [125, 19, 31] and sum(totals) == total
    rates = [pct(x, total) for x in totals]
    assert [round(x, 1) for x in rates] == f["jco_table1_pik3ca_ras_percent"]
    compatible = [k for k in range(total+1) if near(pct(k, total), f["jco_prose_pik3ca_ras_percent"][0])]
    assert compatible == [13]
    safe = f["analyzed_as_treated"]
    all3 = [pct(n, d) for n, d in zip(f["jco_grade3_TEAE_events"], safe)]
    related3 = [pct(n, d) for n, d in zip(f["jco_grade3_drug_related_TEAE_events"], safe)]
    assert near(all3[0], f["cco_prose_rogaratinib_grade3_trAE_percent"])
    assert [round(p, 1) for p in related3] == [32.6, 31.7]
    print("FORT-1 CCO PFS minus original PFS (months; arms):", differences)
    print("FORT-1 Table 1 PIK3CA/RAS counts and rates:", totals, [round(r, 2) for r in rates],
          "prose-compatible count:", compatible[0])
    print("FORT-1 grade 3 TEAE/related TEAE (percent):",
          [round(r, 2) for r in all3], [round(r, 2) for r in related3])
    print("FORT-1 response (%):", [round(pct(n,d),2) for n,d in zip(f["jco_orr_events"], f["randomized"])])
    t2 = e["thor_2"]
    response = [a+b for a,b in zip(t2["cr"], t2["pr"])]
    n, m = t2["randomized"]
    assert [round(pct(a, d), 1) for a, d in zip(response, [n, m])] == t2["orr_percent"]
    rr, lo, hi = range_rr(response[0], n, response[1], m)
    assert round(rr, 2) == t2["rr"]
    assert abs(lo - t2["ann_oncol_rr_ci95"][0]) < .01
    assert round(hi, 2) == t2["ann_oncol_rr_ci95"][1]
    assert abs(hi - t2["cco_table_rr_ci95"][1]) > .19
    assert t2["cco_table_rr_ci95"] == t2["prior_review_rr_ci95"] != t2["ann_oncol_rr_ci95"]
    assert t2["cco_prose_os_ci95"] == t2["ann_oncol_os_ci95"] != t2["cco_table_os_ci95"]
    print("THOR 2 crude RR (95% CI):", f"{rr:.8f} ({lo:.8f}, {hi:.8f})")
    t1 = e["thor_1"]
    assert sum(t1["initial_randomized"]) == 266
    assert sum(t1["full_randomized"]) == 278
    assert sum(t1["full_randomized"]) + sum(t2["randomized"]) == t1["registry_total_enrollment"]
    assert [round(pct(a,d),1) for a,d in zip(t1["initial_orr_events"],t1["initial_randomized"])] == t1["initial_orr_pct"]
    assert [round(pct(a,d),1) for a,d in zip(t1["fuller_orr_events"],t1["full_randomized"])] == t1["fuller_orr_pct"]
    print("THOR registry check:", sum(t1["full_randomized"]), "+", sum(t2["randomized"]), "=", t1["registry_total_enrollment"])


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
