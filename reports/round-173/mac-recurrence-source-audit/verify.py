#!/usr/bin/env python3
"""Offline arithmetic for published aggregate MAC figures, no case data."""
import json
from math import exp
from fractions import Fraction


def pct(a, b):
    return 100 * a / b


def numerator_grid(n, displayed, places):
    # displayed is an integer count of the last printed percent digit.
    unit = 10 ** places
    return [k for k in range(n + 1)
            if (2 * displayed - 1) * n <= 200 * unit * k < (2 * displayed + 1) * n]


# Chiller's grouped person-time only, grouped here as printed treatment bins.
c_time = [Fraction("82.5"), Fraction("65.2"), Fraction("4.8")]
c_events = [2, 1, 0]
c_all = Fraction(sum(c_events)) / sum(c_time)
c_only_treated = Fraction(sum(c_events[:2])) / sum(c_time[:2])
ch = {
    "cohort_n": 48, "event_count": sum(c_events), "person_years": float(sum(c_time)),
    "one_hundred_person_year_rate": 100 * float(c_all),
    "publisher_abstract_percent_per_patient_year": 1.98,
    "publisher_results_percent_per_person_year": 1.97,
    "naive_overall_observed_proportion_percent": pct(sum(c_events), 48),
    "conditional_10yr_constant_hazard_percent": 100 * (1 - exp(-10 * float(c_all))),
    "conditional_10yr_constant_annual_probability_percent": 100 * (1 - (1 - float(c_all)) ** 10),
    "conditional_treated_only_rate_per_100_person_years": 100 * float(c_only_treated),
    "conditional_10yr_constant_hazard_treated_only_percent": 100 * (1 - exp(-10 * float(c_only_treated))),
    "published_explained_10yr_percent": 18,
}

# Aggregate published subtotal fields among seven named subtype categories.
g_total = 7591
g_subtype = [694, 485, 117, 766, 644, 567, 4325]
g_male = [376, 277, 54, 327, 364, 285, 2557]
g_female = [318, 208, 63, 439, 280, 282, 1768]
g_alive = [321, 273, 65, 562, 414, 389, 2436]
goyal = {
    "printed_overall_n": g_total,
    "subtypes_n": g_subtype, "subtype_n_total": sum(g_subtype),
    "published_overall_sex_totals": [4240, 3358],
    "sex_columns_sums": [sum(g_male), sum(g_female)],
    "subtype_total_minus_printed_n": sum(g_subtype) - g_total,
    "published_overall_alive_n": 446,
    "published_overall_alive_percent": 58.8,
    "sum_subtype_alive_columns": sum(g_alive),
    "printed_alive_count_percent_if_overall_n": pct(446, g_total),
    "recomputed_from_subtype_alive_sum_if_overall_head_n": pct(sum(g_alive), g_total),
    "recomputed_from_subtype_alive_sum_if_subtype_n": pct(sum(g_alive), sum(g_subtype)),
    "MAC_alive_percent_positive_control": pct(562, 766),
    "MAC_two_year_DSS_table_prose_neighbor_percent": [99.4, 99.6, 99.6],
    "MAC_five_year_table_and_prose_DSS_positive_control_percent": [99.0, 99.0],
}

n = 223
series = {
    "huang_cited_whole_number_percent": 18,
    "hypothetical_cited_numerator_candidates_if_crude_and_all_223": numerator_grid(n, 18, 0),
    "yu_SEER_source_cohort_n": n,
    "yu_10yr_overall_and_relative_survival_percent": [86.4, 97.7],
    "huang_eyelid_orbit_own_literature_count": 36,
    "huang_eyelid_orbit_reported_local_recurrence": [14, 36, pct(14, 36)],
    "cheung_reported_recurrence": [33, 86, pct(33, 86)],
    "cheung_review_total_n": 93,
}
mx = {
    "printed_percent_both_language_versions": .05,
    "case_n": 49, "specimen_count": 83364,
    "recomputed_case_to_specimen_percent": pct(49, 83364),
    "fixed_specimen_count_numerators_compatible_with_rounding_to_point_zero_five": numerator_grid(83364, 5, 2),
    "percentage_positive_controls": {"first_bin_28_of_49": pct(28, 49),
                                     "second_bin_21_of_49": pct(21, 49)},
}
assert numerator_grid(223, 18, 0) == [40, 41]
assert sum(g_subtype) == sum(g_male) + sum(g_female) == 7598
assert sum(g_alive) == 4460
assert numerator_grid(83364, 5, 2) == list(range(38, 46))
print(json.dumps({"chiller": ch, "goyal_author_manuscript": goyal, "source_comparison": series,
                  "robles_tenorio": mx}, indent=2, sort_keys=True, allow_nan=False))
