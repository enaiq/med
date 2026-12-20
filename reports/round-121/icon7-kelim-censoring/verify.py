#!/usr/bin/env python3
"""Reconcile aggregate counts and published estimand labels."""
import json
import math
from pathlib import Path


def main(e):
    rr = e["rows"]
    enrolled = sum(sum(r["n"]) for r in rr)
    observed = sum(sum(r["s3_deaths"]) for r in rr)
    assert enrolled == e["reported_cohort_n"] == 1386
    assert observed == e["reported_deaths_n"] == 651
    assert enrolled - observed == e["reported_censored_n"] == 735
    assert all(r["table1_deaths"] == r["s3_deaths"] for r in rr)
    print(f"Death counts match in {2 * len(rr)}/8 arm-cells: {enrolled} all, {observed} deaths, {enrolled-observed} censored")
    for r in rr:
        n, d = sum(r["n"]), sum(r["s3_deaths"])
        full, dead = r["km_median_mo"], r["s3_median_mo"]
        full_diff = "NR" if None in full else f"{full[0]-full[1]:+.1f}"
        print(f"{r['risk']} / {r['kelim']}: {d}/{n} ({100*d/n:.3f}%), censored={n-d}, median deltas KM={full_diff}, observed-deaths={dead[0]-dead[1]:+d}")
    hi = next(r for r in rr if r["risk"] == "high" and r["kelim"] == "unfavorable")
    lo = next(r for r in rr if r["risk"] == "low" and r["kelim"] == "unfavorable")
    assert (sum(hi["n"]),sum(hi["s3_deaths"])) == (244,183)
    assert hi["table1_logrank_p"] == .10 and hi["s3_wilcoxon_p"] == .004
    assert lo["km_median_mo"][0] > lo["km_median_mo"][1] and lo["s3_median_mo"][0] < lo["s3_median_mo"][1]
    ci = e["high_unfavorable_control_ci"]
    assert ci["table1"][0] == ci["body"][0] and math.isclose(ci["table1"][1]-ci["body"][1],.7)
    old = e["prior_estimates"]
    assert old["kelim_introduction_labeled_median_mo"] == old["original_rmst_mo"] != old["original_km_mo"]
    u = e["kelim_std_definition"]
    print("Raw-scale illustrations per day:", [round(x*u["raw_cutoff_per_day"],4) for x in u["printed_std_medians_low_high"]])


if __name__ == "__main__":
    main(json.loads(Path(__file__).with_name("aggregate.json").read_text(encoding="utf-8")))
