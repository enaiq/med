#!/usr/bin/env python3
"""Reproduce the public aggregate checks; standard library, no network."""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import json


def rpt(x, decimals=8):
    return round(float(x), decimals)


def printed(k, n, value, places=1):
    half = F(1, 2 * 10**places)
    return F(value) - half <= 100 * F(k, n) < F(value) + half


def yu():
    total = 94
    target = 71
    a, b = "75.5", "38.9"
    low = [(n, k) for n in range(1, total)
           for k in range(n + 1) if printed(k, n, b)]
    high = [(n, k) for n in range(1, total)
            for k in range(n + 1) if printed(k, n, a)]
    by_low_n = {n: k for n, k in low}
    partitions = [(n, k, total - n, by_low_n[total - n])
                  for n, k in high if total - n in by_low_n]
    bound = ((total - low[0][0]) * F("75.55") +
             low[0][0] * F("38.95")) / total
    loose_either_class_nonempty = (93 * F("75.55") + F("38.95")) / total
    onset = F("14.94")
    operation = F("26.06")
    duration = F("11.12")
    eps = F("0.005")
    return {
        "engel_I_II_III_IV": [71, 5, 5, 13],
        "engel_I_percent": rpt(100 * F(target, total)),
        "age_difference_years_center": rpt(operation - onset),
        "age_difference_years_rounding_bounds": [
            rpt(operation - onset - 2 * eps), rpt(operation - onset + 2 * eps)],
        "printed_duration_months_converted_years_bounds": [
            rpt((duration - eps) / 12), rpt((duration + eps) / 12)],
        "smallest_lower_rate_n_and_successes": low[0],
        "cohort_percent_upper_using_only_nonempty_groups": rpt(loose_either_class_nonempty),
        "cohort_percent_upper_using_low_rate_integer_grid": rpt(bound),
        "all_partition_candidates_two_rounded_subgroup_rates": partitions,
        "partition_candidates_also_71_successes": [row for row in partitions if row[1] + row[3] == target],
        "reported_PET_counts_results_discussion": [91, 92],
    }


def historical():
    n = 121
    denominators = [121, 116, 91, 52, 16]
    recurrence_free_count = [87, 83, 69, 41, 11]
    printed_values = ["71.9", "71.6", "75.8", "78.8", "68.8"]
    mmax = F("3.335")
    cohorts = [(39, 3), (36, 4), (16, 5)]
    free = n - sum(size for size, _ in cohorts)

    def moment_at(mean):
        z = (n * mean - sum(size * lo for size, lo in cohorts)) / free
        assert z < min(lo for _, lo in cohorts)
        sse = free * (z - mean)**2 + sum(
            size * (lo - mean)**2 for size, lo in cohorts)
        return z, sse

    z, sse = moment_at(mmax)
    assert z < mmax
    assert all(printed(k, m, p)
               for k, m, p in zip(recurrence_free_count, denominators, printed_values))
    return {
        "class_I_counts": recurrence_free_count,
        "each_followup_denominator": denominators,
        "same_five_printed_rates_reproduced": printed_values,
        "year_five_percent_base_cohort_assessed": rpt(100 * F(16, n)),
        "year_five_estimate_percent": rpt(100 * F(11, 16)),
        "followup_years_printed_mean_and_sd": [3.33, .89],
        "rounding_upper_used_for_mean_and_sd": [rpt(mmax), .895],
        "active_minimum_time_bins_n_and_years": cohorts,
        "relaxed_low_bin_n_and_years_at_mean_upper": [free, rpt(z)],
        "population_SD_lower": rpt(sqrt(sse/n)),
        "sample_SD_lower": rpt(sqrt(sse/(n-1))),
        "pathology_115_over_121_percent": rpt(100*F(115,121)),
        "pathology_115_over_115_percent": 100.0,
        "pathology_denominators_compatible_115_and_93_4_within_1_to_162": [
            p for p in range(115, 163) if printed(115, p, "93.4")],
        "pathology_115_over_parent_123_percent": rpt(100*F(115,123)),
    }


def dong():
    train, valid = (181, 160, 139, 6, F(".14"), F(".16")), (75, 67, 39, 21, F(".15"), F(".17"))
    recover = []
    for group, (n, r1, r2, c2, bs1, bs2) in zip(("training", "same_center_later"), (train, valid)):
        upper = F(n-r1, n)
        e2 = n-r2-c2
        lo2 = F(e2,n)
        hi2 = F(e2,n-c2)
        eps = F(".005")
        extra_one_event_exit = -(-((bs1-eps)*n).numerator // ((bs1-eps)*n).denominator) - (n-r1)
        recover.append({
            "group": group, "n": n, "at_risk_1_and_2": [r1,r2],
            "by_year2_nonrecurrence_censor_count": c2,
            "conditional_by_year2_event_count": e2,
            "year2_KM_recurrence_compatible_bounds_under_endpoint_assumptions": [rpt(lo2),rpt(hi2)],
            "year1_Brier_printed": rpt(bs1),
            "year2_Brier_printed": rpt(bs2),
            "year1_model_free_constant_survival1_Brier_upper_under_endpoint_assumptions": rpt(upper),
            "year1_cohort_KM_constant_Brier_upper_under_endpoint_assumptions": rpt(upper*(1-upper)),
            "year1_rounded_model_Brier_gap_at_least_above_survival1_upper": rpt(bs1-eps-upper),
            "additional_year1_exits_needed_to_make_survival1_Brier_reach_model_printed_lower": extra_one_event_exit,
        })
    return {
        "methods_total_training_validation_train_events": [250, 175, 75, 62],
        "results_total_training_validation_train_events": [256, 181, 75, 65],
        "same_center_later_recurrences_whole_followup": 25,
        "results_minus_methods": [6,6,0,3],
        "yearly_Brier_comparison": recover,
    }


def main():
    p = ArgumentParser()
    p.add_argument("--check", action="store_true")
    opt = p.parse_args()
    out = {"guangdong_Yu": yu(), "beijing_Sun": historical(), "shanghai_Dong": dong()}
    if opt.check:
        saved = json.loads(Path(__file__).with_name("results.json").read_text(encoding="utf8"))
        assert json.loads(json.dumps(out)) == saved
    print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
