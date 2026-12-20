"""Recalculate the public aggregate GNET field checks; Python 3 standard library."""

import json
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, erfc, sqrt


def percent(k, n):
    return F(100 * k, n)


def round_interval(center, places=1):
    center = F(center)
    half = F(1, 2 * 10**places)
    return center - half, center + half


def round_candidates(n, center, places=1, cap=None):
    lo, hi = round_interval(center, places)
    return [k for k in range(min(n, n if cap is None else cap) + 1) if lo <= percent(k, n) < hi]


def val(x):
    return round(float(x), 12)


def two_sided_binom_parity(a, b):
    n = a + b
    tail = F(sum(comb(n, j) for j in range(min(a, b) + 1)), 2**n)
    return min(F(1), 2 * tail)


def chi_parity(a, b):
    return erfc(abs(a - b) / sqrt(2 * (a + b)))


def comparison_chi(a, b, c, d):
    n = a + b + c + d
    x = F(n * (a * d - b * c)**2, (a + b) * (c + d) * (a + c) * (b + d))
    return x, erfc(sqrt(float(x) / 2))


def with_percentages():
    rows = {
        "first_presentation_lung": (1, 33, "0.3"),
        "first_presentation_any_metastasis": (33, 59, "55.9"),
        "ever_recurrence_or_metastasis": (55, 72, "76.4"),
        "os_status_death": (18, 71, "25.4"),
        "os_status_alive": (53, 71, "74.6"),
        "dfs_status_recurrence_or_metastasis": (27, 41, "65.8"),
        "dfs_status_alive_without_disease": (14, 41, "34.1"),
        "g2_histologic_grade": (37, 42, "88.1"),
        "g3_histologic_grade": (5, 42, "11.9"),
    }
    out = {}
    for key, (k, n, printed) in rows.items():
        p = percent(k, n)
        lo, hi = round_interval(printed)
        out[key] = {
            "numerator": k,
            "denominator": n,
            "printed_percent": printed,
            "exact_percent_as_float": val(p),
            "rounded_percent_1dp": f"{float(p):.1f}",
            "truncated_percent_1dp": f"{float(F(p * 10 // 1, 10)):.1f}",
            "ordinary_nearest_rounding_matches": lo <= p < hi,
        }
    assert [k for k in out if not out[k]["ordinary_nearest_rounding_matches"]] == [
        "first_presentation_lung", "dfs_status_recurrence_or_metastasis"
    ]
    return out


def two_year_bounds():
    n, ever = 72, 55
    cutoff = round_interval("81.8")[0] / 100
    conditional_event_count = round_candidates(ever, "81.8")
    assert round_candidates(n, "81.8") == []
    assert conditional_event_count == [45]
    lower_censor = ceil(n - ever / cutoff)
    lower_censor_45 = ceil(n - 45 / cutoff)
    assert lower_censor == 5 and lower_censor_45 == 17
    return {
        "same_group_n": n,
        "ever_event_count": ever,
        "same_group_crude_upper_percent": val(percent(ever, n)),
        "same_group_81_8_percent_integer_candidates": len(round_candidates(n, "81.8")),
        "event_subset_81_8_percent_integer_candidates": conditional_event_count,
        "candidate_percentage_in_event_subset": val(percent(45, ever)),
        "candidate_percentage_in_observed_status_group": val(percent(45, n)),
        "ordinary_km_rounded_target_lower_percent": val(100 * cutoff),
        "ordinary_km_minimum_early_censor_count_if_at_most_55_events": lower_censor,
        "ordinary_km_upper_percent_if_only_4_early_censors": val(percent(55, n - 4)),
        "ordinary_km_minimum_early_censor_count_if_exactly_45_events": lower_censor_45,
        "ordinary_km_upper_percent_if_45_events_and_only_16_early_censors": val(percent(45, n - 16)),
    }


def grading():
    counts = {"G1": 0, "G2": 0, "G3": 0}
    for m, t in product(range(1, 4), range(3)):
        score = 3 + m + t
        grade = "G1" if score <= 3 else "G2" if score <= 5 else "G3"
        counts[grade] += 1
    assert counts == {"G1": 0, "G2": 3, "G3": 6}
    return {
        "nci_grade_score_combinations_if_differentiation_score_is_3": counts,
        "minimum_total_score": 3 + 1 + 0,
        "published_known_grade_n": 42,
        "published_g2": 37,
        "published_g3": 5,
        "printed_os_group_p": ".039",
    }


def upstream_appendices():
    initial = [n for n in range(1, 17) if round_candidates(n, "43.6")]
    assert initial == []
    assert round_candidates(13, "84.6") == [11] and round_candidates(58, "46.6") == [27]
    stat, p = comparison_chi(11, 2, 27, 31)
    return {
        "stockman": {
            "whole": 16,
            "follow_up_available": 12,
            "disease_deaths_published": 6,
            "documented_deaths_as_percent_of_full_series": val(percent(6, 16)),
            "deaths_as_percent_of_followup_subset": val(percent(6, 12)),
            "denominator_count_le_16_compatible_with_43_6_percent": len(initial),
        },
        "green": {
            "ccs_git_total": 13,
            "gnet_total": 58,
            "positive_control_pearson_chi_square": val(stat),
            "positive_control_pearson_p": val(p),
            "green_gnet_and_stockman_naive_count": 58 + 16,
            "max_unique_if_at_least_one_disclosed_shared_observation": 58 + 16 - 1,
        },
    }


def sex_parity():
    lo, hi = round_interval("1.5")
    probabilities = [
        two_sided_binom_parity(f, m)
        for n in range(2, 97)
        for m in range(1, n)
        for f in [n - m]
        if lo <= F(f, m) < hi
    ]
    assert len(probabilities) == 75
    assert two_sided_binom_parity(54, 37) == F(
        2 * sum(comb(91, j) for j in range(38)), 2**91
    )
    return {
        "known_female_count": 54,
        "known_male_count": 37,
        "unknown_sex_count": 5,
        "observed_female_to_male": val(F(54, 37)),
        "two_sided_p_for_1_to_1_balance_if_tested": val(two_sided_binom_parity(54, 37)),
        "pearson_p_for_1_to_1_balance_if_tested": val(chi_parity(54, 37)),
        "allowed_aggregate_ratio_candidates_n_le_96": len(probabilities),
        "smallest_exact_parity_p_in_allowed_ratio_candidates": val(min(probabilities)),
    }


result = {
    "li_pooled_n": {"own_cases": 2, "literature": 94, "total": 96},
    "li_table_2_and_table_3_aggregates": with_percentages(),
    "recurrence_metastasis_two_year_scope": two_year_bounds(),
    "grade_scope": grading(),
    "upstream": upstream_appendices(),
    "conditional_sex_test_and_controls": sex_parity(),
    "directly_attributed_survival_summaries": {
        "approximate_followup_frame_reported": 76,
        "os_range_months": [0.69, 161],
        "os_kaplan_meier_median_months": 61,
        "dfs_range_months": [1, 109],
        "dfs_kaplan_meier_median_months": 10,
    },
}
print(json.dumps(result, indent=2, ensure_ascii=False, sort_keys=True))
