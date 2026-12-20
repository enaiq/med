#!/usr/bin/env python3
"""Offline aggregate verification; requires Python 3 standard library only."""
from math import ceil, erfc, log, sqrt
from statistics import NormalDist
import json

NORMAL = NormalDist()
Z95 = NORMAL.inv_cdf(0.975)


def se(lo, hi):
    return log(hi / lo) / (2 * Z95)


def pval(z):
    return erfc(abs(z) / sqrt(2))


def wald(hr, lo, hi):
    return pval(log(hr) / se(lo, hi))


def event_check(hr, lo, hi, people):
    exact = se(lo, hi)
    upper = se(lo - .005, hi + .005)
    required = 4 / upper**2
    return {
        "published_hr_ci": [hr, lo, hi],
        "nominal_se": exact,
        "largest_se_at_two_decimal_precision": upper,
        "ordinary_wald_p_from_central_numbers": wald(hr, lo, hi),
        "least_se_allowed_by_n_equal_binary_single_event": 2 / sqrt(people),
        "continuous_event_lower_bound": required,
        "integer_event_lower_bound": ceil(required),
        "events_within_reported_people": ceil(required) <= people
    }


def score_check(hr, lo, hi, p_conservative):
    fit = se(lo + .005, hi - .005)
    r = hr + .005
    # CS bound maximized across printed intervals (r > 1).
    b = (r - 1)**2 / (r * fit**2)
    printed_chisq_lower = NORMAL.inv_cdf(1 - p_conservative/2)**2
    compressed_var_fraction = b / printed_chisq_lower
    return {
        "published_hr_ci": [hr, lo, hi],
        "conservative_printed_p_upper": p_conservative,
        "printed_chisq_lower": printed_chisq_lower,
        "chisq_upper_equal_variance": b,
        "p_lower_equal_variance": pval(sqrt(b)),
        "largest_allowed_variance_fraction_if_same_breslow_score":
            compressed_var_fraction,
        "min_variance_reduction_fraction_if_same_breslow_score":
            1 - compressed_var_fraction
    }


def rnd2(x):
    return f"{x:.2f}"


people = 21
event = event_check(1.40, .62, 3.15, people)
age = event_check(1.96, .68, 5.68, people)
scores = {
    "OS": score_check(5.62, 1.66, 19.08, .001),
    "PFS": score_check(2.98, 1.03, 8.66, .0075),
}
# A synthetic point estimate/CI compatible with all four rounded margin-OS
# aggregates. This is a positive rounding control, not reconstructed data.
margin_l, margin_u = .343, 2.86
margin = sqrt(margin_l * margin_u)
mp = wald(margin, margin_l, margin_u)
assert [rnd2(x) for x in (margin, margin_l, margin_u)] == ["0.99", "0.34", "2.86"]
assert f"{mp:.3f}" == "0.986"
assert event["integer_event_lower_bound"] == 23
assert event["events_within_reported_people"] is False
assert age["events_within_reported_people"] and f"{age['ordinary_wald_p_from_central_numbers']:.3f}" == "0.214"
assert scores["OS"]["p_lower_equal_variance"] > .001
assert scores["PFS"]["p_lower_equal_variance"] > .0075

r = {
    "cai_literature_cohort": {
        "size": people,
        "publications": 20,
        "table2_metastasis": event,
        "table2_age_positive_control": age,
        "score_bounds": scores,
        "margin_os_rounded_positive_control": {
            "published_hr_ci_p": [.99, .34, 2.86, .986],
            "compatible_parameter_witness": [margin, margin_l, margin_u, mp]
        },
    },
    "domestic_native_groups": {
        "anzhen_pathology_n": 13,
        "anzhen_pathology_group_with_reported_mean_n": 10,
        "anzhen_echo_n": 12,
        "anzhen_echo_primary_specimen_n": 11,
        "anzhen_echo_followup_n": 6,
        "pumch_2021_n": 14,
        "pumch_2021_site_sum": 8 + 6,
        "pumch_2021_group_median_days": 305,
        "pumch_2023_n": 25
    },
    "hamidi_abstract": {
        "whole_primary_cardiac_sarcoma_median_months": 6,
        "whole_histology_stratified_by_surgery_months": [12, 1]
    }
}
print(json.dumps(r, indent=2, sort_keys=True))
