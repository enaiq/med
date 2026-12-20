#!/usr/bin/env python3
"""Verify published aggregate arithmetic, labels, and example eligibility logic."""
from decimal import Decimal as D, ROUND_HALF_UP
from json import loads
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

DATA = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def pc(x, n):
    return str((D(x) * D(100) / D(n)).quantize(D("0.01"), rounding=ROUND_HALF_UP))


def covers_one(ci):
    return ci[0] <= 1 <= ci[1]


def wald_from_rounding_only(row):
    """Illustrative P from a rounded HR/CI, not a trial-reported test."""
    lo, hi = row["ci"]
    se = (log(hi) - log(lo)) / (2 * NormalDist().inv_cdf(0.975))
    return erfc(abs(log(row["hr"]) / se) / sqrt(2))


def endpoint_layers():
    d = DATA["db06"]
    assert sum(d["early_low"]["n"]) == 713
    assert sum(d["central_ultralow"]["n"]) == 152
    assert (sum(d["randomized"]) - sum(d["early_low"]["n"])
            == sum(d["central_ultralow"]["n"]) + d["irt_ultralow_reclassified_central_low"]
            == d["fda_ultralow"]["n"] == 153)
    for k in ["early_low", "early_itt", "central_ultralow", "fda_low", "fda_itt", "fda_ultralow"]:
        x = d[k]
        assert covers_one(x["ci"]) == ("ultralow" in k)
        print(f"{k}: median={x['median']}; HR={x['hr']} CI={x['ci']}; "
              f"CI contains 1={covers_one(x['ci'])}; "
              f"approximate Wald p (rounded input)={wald_from_rounding_only(x):.6g}")


def in_source_lines(l, a, c):
    """Treatment-history clause only, with common criteria held fixed."""
    return l >= 2 or (l == 1 and (a or c))


def in_guide_sentence(l, c):
    """Read the guide's printed alternatives with l as metastatic lines."""
    return l >= 2 or c


def line_ledger():
    d, db = DATA["eligibility"], DATA["db06"]
    for x in d["examples"]:
        print("Prior-line example, official clause then guideline-literal:",
              x, in_source_lines(x["L"], x["A"], x["C"]), in_guide_sentence(x["L"], x["C"]))
    assert in_source_lines(1, True, False) and not in_guide_sentence(1, False)
    assert in_source_lines(1, False, True) and in_guide_sentence(1, True)
    for k in ("n", "event"):
        assert d["exact_1"][k] == [
            a + b for a, b in zip(d["exact_1_fast_cdk46"][k], d["exact_1_remaining"][k])
        ]
    have_line = [sum(d[s]["n"][arm] for s in ("exact_1", "exact_2", "ge3"))
                 for arm in range(2)]
    assert have_line == d["arms_observed_ge1"] == [435, 428]
    ledger_events = [sum(d[s]["event"][arm] for s in ("exact_1", "exact_2", "ge3"))
                     for arm in range(2)]
    residual_n = [a - b for a, b in zip(d["n_each"], have_line)]
    residual_events = [a - b for a, b in zip(db["birc_pfs_events"], ledger_events)]
    assert d["n_each"] == db["randomized"] and residual_n == [1, 2] and residual_events == [1, 1]
    n, one, fast, rem = (
        sum(d["n_each"]), sum(d["exact_1"]["n"]), sum(d["exact_1_fast_cdk46"]["n"]),
        sum(d["exact_1_remaining"]["n"])
    )
    assert (n, one, fast, rem) == (866, 147, 77, 70)
    print(f"Exactly-one-line subgroup = {one} ({fast} rapid, {rem} remaining); "
          f"remaining: {pc(rem, n)}% of ITT, {pc(rem, one)}% of exactly one line")
    print(f"Exactly one line: {pc(one, sum(have_line))}% of the {sum(have_line)} "
          f"with a metastatic ET line; {pc(one, n)}% of ITT")
    print("ITT minus line-count ledger per arm, participants and BICR events:",
          residual_n, residual_events)


def db04_layers():
    x = DATA["db04"]
    planned = sum(x["plan_hr_status"])
    actual = sum(x["randomized_irt_hr_status"])
    assert planned == 540 and actual == sum(x["randomized_arms"]) == 557
    assert sum(x["hr_positive_primary_arms"]) == x["randomized_irt_hr_status"][0] == 494
    assert sum(x["hr_negative_edc_exploratory_arms"]) == 58
    diff = [a - b for a, b in zip(x["randomized_irt_hr_status"], x["plan_hr_status"])]
    assert diff == [14, 3]
    print("DB04 planned -> randomized by HR strata:", x["plan_hr_status"],
          "->", x["randomized_irt_hr_status"], "additional", diff,
          "corrected exploratory HR-negative denominator",
          sum(x["hr_negative_edc_exploratory_arms"]))
    print("DB04 same-trial overall OS by cutoff:", [
        (x[s]["cutoff"], x[s]["os_all"], x[s]["os_all_hr"]) for s in ("primary", "later")
    ])


if __name__ == "__main__":
    endpoint_layers()
    line_ledger()
    db04_layers()
