#!/usr/bin/env python3
"""Offline checks of the article's published aggregate quantities."""
import json
from math import comb, fsum
from pathlib import Path
import sys


def mass(n, k, p):
    return comb(n, k) * p**k * (1 - p)**(n - k)


def area(n, lower, upper, p):
    return fsum(mass(n, i, p) for i in range(max(0, lower), min(n, upper) + 1))


def exact_ci(k, n, alpha=.05):
    def invert(predicate):
        a, b = 0., 1.
        for _ in range(80):
            p = (a + b) / 2
            if predicate(p):
                b = p
            else:
                a = p
        return (a + b) / 2

    return (
        100 * invert(lambda p: area(n, k, n, p) >= alpha / 2) if k else 0.,
        100 * invert(lambda p: area(n, 0, k, p) <= alpha / 2) if k < n else 100.,
    )


def show(k, n):
    return f"{k}/{n} = {100*k/n:.6f}%"


def compatible(n, displayed_percent):
    return [k for k in range(n + 1) if round(100*k/n, 1) == displayed_percent]


def simon(p, cfg):
    n1 = cfg["stage1_n"]
    n2 = cfg["final_n"] - n1
    return fsum(
        mass(n1, k, p) * area(n2, cfg["final_min"] - k, n2, p)
        for k in range(cfg["stage1_min"], n1 + 1)
    )


def main(data):
    a = data["desmopaz"]
    assert sum(a["randomized"]) == a["frontiers_cited_randomized_total"] == 72
    assert sum(a["frontiers_cited_randomized_count"]) == 70
    assert a["frontiers_cited_randomized_count"] != a["randomized"]
    assert sum(a["treated"]) == 70 and sum(a["activity_evaluable"]) == 66
    for k, n in a["early_conference_nonprogression"]:
        print("2018 six-month non-progression", show(k, n))
    mat = a["journal_6_month_nonprogression"]
    for (k, n), shown, ci in zip(mat, a["journal_6_month_printed_percent"], a["journal_6_month_ci_percent"]):
        assert compatible(n, shown) == [k]
        recovered = exact_ci(k, n)
        assert [round(v, 1) for v in recovered] == ci
        print("2019 six-month non-progression", show(k, n), "95% CI", *(f"{x:.6f}" for x in recovered))
    for n, shown, ci in zip(a["european_6_month_denominator"], a["european_6_month_printed_percent"], a["european_6_month_ci_percent"]):
        (k,) = compatible(n, shown)
        recovered = exact_ci(k, n)
        assert [round(v, 1) for v in recovered] == ci
        print("EU 2022 six-month non-progression", show(k, n), "95% CI", *(f"{x:.6f}" for x in recovered))
    assert [round(100*k/n) for k, n in mat] == a["cited_cn_2024_six_month_percent"]
    r = a["journal_response"]
    assert [round(100*k/n) for k, n in r] == [37, 25]
    for k, n in r:
        print("2019 RECIST objective response", show(k, n))
    k, n = a["early_b_arm_any_shrinkage"]
    assert k == sum(a["early_b_arm_shrinkage_breakdown"])
    assert a["cited_cn_2021_orr_percent"] == [round(100*k/n), round(100*r[0][0]/r[0][1])]
    print("2018 chemotherapy any shrinkage", show(k, n))
    assert a["cansarcc_cited_pazopanib_estimate_ci_percent"] == [a["journal_6_month_printed_percent"][0], *a["journal_6_month_ci_percent"][1]]
    print("chemotherapy at 12m KM minus 6m binary:",
          f'{a["journal_pfs_12_24_percent"][0][1] - a["journal_6_month_printed_percent"][1]:.1f} pp (different estimands)')
    cfg = a["simon_design"]
    alpha, power = [simon(cfg[key], cfg) for key in ("p0", "p1")]
    assert alpha < .05 and power > .8
    print("single-arm Simon alpha/power:", f"{alpha:.9f}", f"{power:.9f}")

    d = data["defi"]
    affected, at_risk = d["current_ovarian_incidence"]
    on, off = d["july_resolution"]
    assert on + off + d["july_continuing_unresolved"] + d["july_stopped_followup_missing"] == affected
    assert round(100*(on+off)/affected) == d["wu_printed_after_stopping_percent"]
    assert round(100*off/affected) != d["wu_printed_after_stopping_percent"]
    print("DeFi ovarian events", show(affected, at_risk))
    print("July: any resolution", show(on+off, affected), "; observed post-discontinuation among all affected", show(off, affected))
    old = d["october_resolution"]
    assert sum(d["october_observed_followup_by_status"]) + d["october_incomplete_followup"] == affected
    assert old[1] == d["october_observed_followup_by_status"][1]
    print("October: any resolution", show(sum(old), affected),
          "; post-discontinuation among observed", show(old[1], d["october_observed_followup_by_status"][1]))
    for k, n in d["grade_3_plus_population"]:
        print("Grade >=3 patient proportions", show(k, n))
    assert [round(100*k/n) for k, n in data["sorafenib"]["objective_response"]] == [33, 20]
    print("PASS")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--stdin":
        main(json.load(sys.stdin))
    else:
        main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
