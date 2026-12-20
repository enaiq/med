#!/usr/bin/env python3
"""Offline aggregate checks for the published PAPILLON and EXCLAIM-2 fields."""
import json
from decimal import Decimal
from math import comb, exp, fsum, log, sqrt
from pathlib import Path
from statistics import NormalDist

Z95 = NormalDist().inv_cdf(0.975)


def rounded_pct(x, n, decimal_places=0):
    scale = 100 * 10 ** decimal_places
    return ((2 * scale * x + n) // (2 * n)) / 10 ** decimal_places


def binom_mass(j, n, p):
    return comb(n, j) * p ** j * (1 - p) ** (n - j)


def exact_binom_ci(x, n):
    # Clopper-Pearson, with monotone bisection for the two exact binomial tails.
    def root(terms, target, increasing):
        lo, hi = 0.0, 1.0
        for _ in range(65):
            p = (lo + hi) / 2
            below = fsum(binom_mass(j, n, p) for j in terms) < target
            if below == increasing:
                lo = p
            else:
                hi = p
        return (lo + hi) / 2

    return [0.0 if x == 0 else root(range(x, n + 1), .025, True),
            1.0 if x == n else root(range(x + 1), .025, False)]


def log_wald(est, se):
    return [est * exp(s * Z95 * se) for s in (-1, 1)]


def binary_effects(y, n):
    a, c = y
    n1, n0 = n
    b, d = n1 - a, n0 - c
    rr = (a / n1) / (c / n0)
    rr_se = sqrt(1 / a - 1 / n1 + 1 / c - 1 / n0)
    odds = a * d / (b * c)
    odds_se = sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    total_yes = a + c
    # Fisher two-sided p: sum probabilities of tables at most as probable
    # as the observed table, for fixed arm sizes and total responses.
    obs = comb(n1, a) * comb(n0, c)
    tail = sum(w for j in range(max(0, total_yes - n0), min(n1, total_yes) + 1)
               if (w := comb(n1, j) * comb(n0, total_yes - j)) <= obs)
    return {"rates": [a / n1, c / n0],
            "arm_exact_95_ci": [exact_binom_ci(a, n1), exact_binom_ci(c, n0)],
            "risk_difference_pp": 100 * (a / n1 - c / n0),
            "crude_rr": rr, "crude_rr_log_wald_95": log_wald(rr, rr_se),
            "crude_or": odds, "crude_or_log_wald_95": log_wald(odds, odds_se),
            "two_sided_fisher_p": tail / comb(n1 + n0, total_yes)}


def dcr_check(row, n):
    for v in range(2):
        assert row["cr"][v] + row["pr"][v] == row["response"][v]
        assert row["response"][v] + row["stable"][v] == row["dcr"][v]
        assert row["dcr"][v] + row["progression"][v] + row["not_evaluable"][v] == n[v]
    y = row["dcr"]
    table_rounded = [rounded_pct(x, s) for x, s in zip(y, n)]
    assert table_rounded == row["dcr_printed_percent"]
    text = row["dcr_prose_percent"]
    return {
        "exact_percent": [100 * x / s for x, s in zip(y, n)],
        "table_rounded_percent": table_rounded,
        "prose_percent": text,
        "numerators_compatible_with_prose_if_published_denominator_fixed":
            [[i for i in range(den + 1) if rounded_pct(i, den) == p]
             for den, p in zip(n, text)],
        "denominators_compatible_with_prose_if_table_numerator_fixed":
            [[i for i in range(x, den + 1) if rounded_pct(x, i) == p]
             for x, den, p in zip(y, n, text)],
        "percent_after_removing_all_table_not_evaluable":
            [rounded_pct(x, den - missing) for x, den, missing in
             zip(y, n, row["not_evaluable"])]
    }


def check(d):
    p = d["papillon"]
    q = p["initial"]
    y = q["all_bicr_response"]
    p_den = q["baseline_measurable"]
    assert [r + s for r, s in zip(y["cr"], y["pr"])] == y["n"]
    assert [rounded_pct(v, n) for v, n in zip(y["n"], p_den)] == y["printed_percent"]
    unconfirmed_statistics = binary_effects(y["n"], p_den)
    ci_percent_display = [[round(100 * z) for z in c] for c in unconfirmed_statistics["arm_exact_95_ci"]]
    assert ci_percent_display == y["printed_arm_ci"]
    conf = q["confirmed_bicr_response"]
    assert [rounded_pct(v, n, 1) for v, n in zip(conf["n"], p_den)] == conf["percent_ema"]
    assert [rounded_pct(v, n) for v, n in zip(conf["n"], p_den)] == conf["percent_fda"]
    confirmed_statistics = binary_effects(conf["n"], p_den)
    confirmed_display = [[round(100 * z, 1) for z in ci]
                         for ci in confirmed_statistics["arm_exact_95_ci"]]
    assert confirmed_display == conf["ema_arm_ci"]
    assert rounded_pct(sum(q["cox_os_interim"]["events"]), q["cox_os_interim"]["final_plan_deaths"]) == 33
    f = p["final_os"]
    cx = [a["on_protocol_second_line"] + a["off_protocol_second_line"] for a in (q, f)]
    denom = [a["chemotherapy_discontinued_for_progression"] for a in (q, f)]
    assert cx == [71, 97] and denom == [107, 128] and q["randomized"][1] == 155
    assert [rounded_pct(x, n) for x, n in zip(cx, denom)] == [66, 76]
    x = d["exclaim2"]
    x_den = x["randomized"]
    flags = dcr_check(x["table_2"]["investigator"], x_den)
    assert flags["numerators_compatible_with_prose_if_published_denominator_fixed"] == [[166, 167], [145, 146]]
    assert flags["denominators_compatible_with_prose_if_table_numerator_fixed"] == [[177, 178], [173, 174]]
    x_pfs = x["pfs"]
    e = sum(x_pfs["observed_events"])
    assert e == x_pfs["esmo_abstract_calls_planned"] == 184
    # The signs opposite the futility cutoff persist with +/- half a displayed unit.
    unit = Decimal("0.005")
    assert Decimal(str(x_pfs["stratified_fig2a"]["hr"])) - unit > x_pfs["futility_if_hr_greater_than"]
    assert Decimal(str(x_pfs["unstratified_fig2b_overall"]["hr"])) + unit < x_pfs["futility_if_hr_greater_than"]
    assert all(fit["ci"][0] < 1 < fit["ci"][1]
               for fit in (x_pfs["stratified_fig2a"], x_pfs["unstratified_fig2b_overall"]))
    return {
        "papillon_response_including_unconfirmed": unconfirmed_statistics,
        "papillon_response_confirmed": confirmed_statistics,
        "papillon_ordinary_rr_if_randomized_denominators_used": binary_effects(y["n"], q["randomized"])["crude_rr"],
        "papillon_rr_range_from_display_only": [(73 - .5) / (47 + .5), (73 + .5) / (47 - .5)],
        "papillon_postprogression_crossover_fraction": [a / b for a, b in zip(cx, denom)],
        "papillon_crossover_fraction_of_all_control_randomized": [a / q["randomized"][1] for a in cx],
        "papillon_final_median_contrast_months": {k: round(a["median_months"][0] - a["median_months"][1], 1)
                                                for k, a in (("itt", f["itt"]), ("ipcw", f["ipcw"]))},
        "exclaim2_interim_planned_events": x_pfs["planned_interim_events"],
        "exclaim2_interim_actual_events": e,
        "exclaim2_interim_observed_over_expected_and_planned_over_expected":
            [e / x_pfs["expected_events"], x_pfs["planned_interim_events"] / x_pfs["expected_events"]],
        "exclaim2_investigator_dcr": flags,
        "exclaim2_bicr_dcr_positive_control": dcr_check(x["table_2"]["bicr"], x_den),
        "exclaim2_bicr_confirmed_response_control": binary_effects(x["table_2"]["bicr"]["response"], x_den),
        "exclaim2_downstream_p_original_and_review": [x_pfs["stratified_fig2a"]["p"],
                                                      x["transmittal"]["drugs_review_p"]]
    }


def main():
    evidence = Path(__file__).with_name("evidence.json")
    print(json.dumps(check(json.loads(evidence.read_text(encoding="utf-8"))), indent=2))


if __name__ == "__main__":
    main()
