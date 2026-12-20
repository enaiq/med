"""Verify published aggregates for primary renal Ewing sarcoma; Python stdlib only."""

import json
from fractions import Fraction as F
from functools import cache
from math import comb, erfc, sqrt


def asnum(x):
    return round(float(x), 12)


def half_interval(value, places):
    v = F(value)
    half = F(1, 2 * 10**places)
    return v - half, v + half


def fraction_count(n_max, percentage, digits=1):
    lo, hi = half_interval(percentage, digits)
    return sum(lo <= F(100*k, n) < hi for n in range(1, n_max + 1) for k in range(n + 1))


def northwestern_survival():
    n, deaths, censor_budget = 16, 14, 2
    lo, hi = [x/100 for x in half_interval("56.3", 1)]
    ds = []
    for d in range(deaths + 1):
        lower = F(n-censor_budget-d, n-censor_budget)
        upper = F(n-d, n)
        if lo <= upper and lower < hi:
            ds.append(d)
    assert ds == [7]
    with_one_censor_latest_before_7th = F(10, 16)*F(8, 9)
    assert with_one_censor_latest_before_7th < lo
    max_events_prior_to_os_median = n//2-1
    last_12_month_events = ds[0]
    max_events_in_gap = max_events_prior_to_os_median - last_12_month_events
    assert max_events_in_gap == 0
    subgroup_medians = {"ki67_lower_expression": 20, "bcl2_positive_in_results": 24}
    median26_lo = half_interval(26, 0)[0]
    assert all(half_interval(p, 0)[0] > 12 and half_interval(p, 0)[1] < median26_lo for p in subgroup_medians.values())
    return {
        "initial_n": n,
        "overall_died": deaths,
        "non_event_budget": censor_budget,
        "published_os_at_12_month_percent": 56.3,
        "published_1_year_rounding_window_fraction": [asnum(lo), asnum(hi)],
        "km_lowest_possible_survival_if_6_deaths_by_year_1": asnum(F(8, 14)),
        "km_highest_possible_survival_if_8_deaths_by_year_1": 0.5,
        "km_highest_survival_if_7_deaths_and_one_effective_censor": asnum(with_one_censor_latest_before_7th),
        "candidate_death_counts_by_year_1_from_bounds": ds,
        "ordinary_pooled_km_death_budget_before_body_median": max_events_prior_to_os_median,
        "additional_deaths_available_in_open_gap_after_month_12": max_events_in_gap,
        "overall_median_os_abstract_vs_body_months": [14, 26],
        "overall_median_followup_body_months": 14,
        "body_median_rounding_lower_edge_months": asnum(median26_lo),
        "subgroup_medians_inside_open_gap_months": subgroup_medians,
        "five_year_os_and_max_observed_followup": {"published_percent": 0, "horizon_months": 60, "max_followup_months": 56},
    }


def t4_twosided(t):
    u = abs(t) / sqrt(4 + t*t)
    return 1 - 1.5*u + 0.5*u**3


@cache
def standard_logrank_values(a, b, remaining, u, v):
    """Distinct finite chi-squares over aggregate risk/state counts, with tied deaths."""
    n = a+b
    if remaining == 0:
        return frozenset((u*u/v,)) if v else frozenset()
    if n < remaining:
        return frozenset()
    out = set()
    if a:
        out |= standard_logrank_values(a-1, b, remaining, u, v)
    if b:
        out |= standard_logrank_values(a, b-1, remaining, u, v)
    for d in range(1, min(n, remaining) + 1):
        for da in range(max(0, d-b), min(a, d) + 1):
            shift = F(da) - F(d*a, n)
            extra = F(d*(n-d)*a*b, n*n*(n-1)) if n > 1 else F()
            out |= standard_logrank_values(a-da, b-d+da, remaining-d, u+shift, v+extra)
    return frozenset(out)


def pku_six():
    n_a, n_b = 4, 2
    mean_a, mean_b, maximum = 47, 16, 72
    a_lo, a_hi = half_interval(mean_a, 0)
    b_lo, b_hi = half_interval(mean_b, 0)
    m_lo, _ = half_interval(maximum, 0)
    assert n_b*b_hi < m_lo and a_lo > b_hi
    max_t_bound = 2*(a_hi-b_lo)/(m_lo-a_hi)
    max_t_point = F(2*(mean_a-mean_b), maximum-mean_a)
    assert max_t_bound == F(8, 3) and t4_twosided(max_t_bound) >= 0.05599
    logrank = standard_logrank_values(n_a, n_b, 2, F(), F())
    ps = sorted((erfc(sqrt(float(x)/2)), x) for x in logrank)
    lo, hi = [float(x) for x in half_interval(".031", 3)]
    low = max(p for p, _ in ps if p < lo)
    high = min(p for p, _ in ps if p >= hi)
    assert len(ps) == 41 and not any(lo <= p < hi for p, _ in ps)
    assert round(low, 6) == 0.026883 and round(high, 6) == 0.038947
    # Feasible synthetic aggregates for an unequal-variance control; no timelines/records.
    m_a, m_b, m_max = F("47.2"), F(16), F(72)
    w_a = ((m_max-m_a)/3)**2
    w_b = w_a/3
    mean_all = (n_a*m_a+n_b*m_b)/(n_a+n_b)
    welch_df = (w_a+w_b)**2 / (w_a**2/3 + w_b**2)
    welch_t = (m_a-m_b) / sqrt(float(w_a+w_b))
    w_p = t4_twosided(welch_t)
    assert n_a*m_a > m_max and w_b <= m_b*m_b and welch_df == 4 and lo <= w_p < hi
    return {
        "group_sizes": [n_a, n_b],
        "stated_mean_months": [mean_a, mean_b],
        "whole_max_observed_months": maximum,
        "whole_death_count": 2,
        "weighted_arithmetic_mean_for_printed_group_means": asnum(F(4*47+2*16, 6)),
        "printed_group_p": .031,
        "ordinary_pooled_two_sided_t_rounded_sharp_supremum": asnum(max_t_bound),
        "ordinary_pooled_two_sided_p_rounded_lower_bound": asnum(t4_twosided(max_t_bound)),
        "ordinary_pooled_two_sided_p_point_value_lower_bound": asnum(t4_twosided(max_t_point)),
        "ordinary_logrank_finite_unique_values": len(ps),
        "ordinary_logrank_p_in_0_031_rounding": 0,
        "ordinary_logrank_p_nearest_below_and_above_printed": [asnum(low), asnum(high)],
        "abstract_welch_control": {"df": asnum(welch_df), "pooled_of_control_group_means": asnum(mean_all), "p": asnum(w_p)},
        "exchangeable_label_configurations_if_exact": comb(6, 2),
        "exchangeable_label_exact_p_lower_bound": asnum(F(1, comb(6, 2))),
    }


def old_sources():
    m1 = [24, 4.5, 15.1]
    controls = [[5, 2.4, 7.6], [22, 17.9, 26.1]]
    assert all(l <= p <= u for p, l, u in controls)
    assert F("23.5") > F("15.15")
    return {
        "risi_2012_and_2013_pooled_counts": [117, 116],
        "two_editions_printed_m1_os_median_CI_months": m1,
        "point_minus_ci_high_months": asnum(F(24)-F("15.1")),
        "minimal_delta_with_printed_precision_months": asnum(F("23.5")-F("15.15")),
        "consistent_endpoint_CI_controls_months": controls,
        "risi18m_metastatic_vs_nonmetastatic_os_percent": [60, 85],
        "risi12m_m0_chemotherapy_comparator_os_percent": [93, 75],
        "risi12m_m0_chemotherapy_comparator_p": .092,
        "later_attributed_24m_surgery_comparator_percent": [80, 30],
    }


def categorical_fields():
    p53 = fraction_count(16, "87.0")
    assert p53 == 0
    return {
        "p53_count_compatible_integer_fractions_through_16": p53,
        "p53_reported_abstract_percentage": 87.0,
        "p53_published_body_phenotype_fraction_percent": asnum(F(100*10, 16)),
        "rosette_words_count_fraction_percent": asnum(F(100*9, 16)),
        "rosette_inconsistent_bracket_fraction_percent": asnum(F(100*3, 16)),
        "bcl2_median_months_in_results_positive_then_negative": [24, 10],
        "bcl2_median_months_in_discussion_labelled_positive": 10,
    }


out = {
    "northwestern_16_survival_budget": northwestern_survival(),
    "pku_third_6_os_group_statistics": pku_six(),
    "native_cohort_frames": {
        "pku_third_2024": {"renal_surgery_total": 388, "renal_ewing_total": 7, "with_thrombus": 6},
        "pku_multi_center_2026": {"sources": [11, 4, 2], "with_thrombus": 17},
        "zhengzhou_2015_preselected_vena_cava_thrombus": 5,
    },
    "northwestern_categorical_fields": categorical_fields(),
    "risi_and_citation_chain": old_sources(),
}
print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False))
