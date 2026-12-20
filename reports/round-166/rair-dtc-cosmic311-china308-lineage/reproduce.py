#!/usr/bin/env python3
"""Offline checks from public aggregate trial and publication values."""
import json
import sys
from fractions import Fraction
from math import comb
from pathlib import Path


def fisher_first(success, treated, control):
    """Two-sided probability-ordering Fisher when all successes are treated."""
    probs = {
        i: comb(treated, i) * comb(control, success - i)
        for i in range(max(0, success - control), min(success, treated) + 1)
    }
    return Fraction(sum(v for v in probs.values() if v <= probs[success]),
                    comb(treated + control, success))


def matching_counts(n, displayed):
    rate = Fraction(str(displayed))
    u = Fraction(1, 20)
    return [k for k in range(n + 1)
            if rate - u <= Fraction(100 * k, n) < rate + u]


def percent(k, n):
    return f"{(100 * k / n):.6f}%"


def main(d):
    c = d["cosmic"]
    a, b, s = c["original"], c["update"], c["subgroups_2024"]
    d308, fda = d["china308"], c["fda"]
    p = fisher_first(a["orr_events"][0], *a["orr_n"])
    q = fisher_first(b["orr_events"][0], *b["itt_n"])
    kmin = next(k for k in range(a["orr_n"][0] + 1)
                if fisher_first(k, *a["orr_n"]) <= a["orr_alpha"])
    assert a["orr_events"][1] == b["orr_events"][1] == 0
    assert round(float(p), 3) == a["orr_p"]
    assert round(float(p), 4) == fda["orr_first_p"]
    assert round(float(q), 4) == b["orr_p"] and p > a["orr_alpha"]
    print("First/extended exact two-sided Fisher:", f"{float(p):.12f}", f"{float(q):.12f}")
    print("First lock, same denominators/placebo zero: first compatible count with p <= alpha:", kmin)
    print("Fisher at 11 and 12:", *(f"{float(fisher_first(k,*a['orr_n'])):.12f}" for k in (11,12)))
    point = 100 * (1 - Fraction(str(a["pfs_hr"])))
    rc = [100 * (1 - Fraction(str(v))) for v in a["pfs_hr_ci"][::-1]]
    printed = d["circulation"]["cn_review_cosmic_first_pfs_relative_hazard_reduction_pct"]
    assert point == 78 and rc == [64, 87] and printed == rc[1]
    print("PFS relative hazard reduction point, transformed original 96% interval, review:", point, rc, printed)
    n308 = sum(d308["itt_n"])
    prior308 = [sum(d308["prior_zero_by_arm"]), sum(d308["prior_one_by_arm"])]
    assert sum(prior308) == n308
    n311 = sum(b["itt_n"])
    prior311 = [sum(b["prior_tki_one_by_arm"]), sum(b["prior_tki_two_by_arm"])]
    assert n311 - sum(prior311) == 1
    reported = d["circulation"]["cn_review_cosmic_prior_one_or_two_pct"]
    assert all(matching_counts(n308, p) == [n] for p, n in zip(reported, prior308))
    print("308 prior 0/1:", prior308, n308, *(percent(n, n308) for n in prior308))
    print("COSMIC updated prior 1/2:", prior311, n311, *(percent(n, n311) for n in prior311),
          "table remainder:", n311 - sum(prior311))
    for n in (sum(a["pfs_n"]), sum(prior311), n311):
        print("Counts rounding to domestic 74.8/25.2 at", n, [matching_counts(n, p) for p in reported])
    assert sum(s["both"]) == 60 and prior311[1] - sum(s["both"]) == 6
    before = [[v - x for v, x in zip(b[drug], b["both_by_arm"])]
              for drug in ("sorafenib_by_arm", "lenvatinib_by_arm")]
    after = [s["sorafenib_without_lenvatinib"], s["lenvatinib_without_sorafenib"]]
    assert before == [[62, 33], [69, 34]] and after == [[63, 33], [68, 34]]
    print("First named-TKI totals minus both, updated subgroup published:", before, after)
    print("308 treated active-arm grade >=3 counts compatible with 1-decimal values:",
          [matching_counts(d308["itt_n"][0], p) for p in d308["all_cause_grade_ge3_pct_active"]])
    assert d["circulation"]["cn_review_anlotinib_pfs_months"] == d["anlotinib"]["randomized_pfs_months"]


if __name__ == "__main__":
    if "--stdin" in sys.argv:
        main(json.load(sys.stdin))
    else:
        main(json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
