#!/usr/bin/env python3
"""Offline audit from published counts and printed survival estimates only."""
import json
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, exp, sqrt
from statistics import NormalDist


def pct(num, den):
    return round(float(100 * F(num, den)), 8)


def printed_bin(center, places):
    scale = 10 ** places
    center = F(str(center))
    half = F(1, 2 * scale)
    return (center - half) / 100, (center + half) / 100


def compatible_denominators(num, center, places, minimum, maximum):
    lo, hi = printed_bin(center, places)
    # Closed endpoints are conservative for unknown ties-at-half conventions.
    return [d for d in range(max(num, minimum), maximum+1) if lo <= F(num, d) <= hi]


def aggregate_at_fixed_deaths(n, deaths, y, interval):
    """Distinct exact (KM, Greenwood sum) pairs meeting the printed KM bin."""
    lo, hi = interval
    pairs = set()

    def visit(risk, left, s, greenwood):
        if left == 0:
            if lo <= s <= hi:
                pairs.add((s, greenwood))
            return
        # A tied d at r equals d sequential event factors before censoring.
        # Largest possible remaining product is contiguous at the largest r.
        # A valid branch always leaves enough at-risk persons at cutoff.
        if risk - left < y or s * F(risk - left, risk) < lo:
            return
        if s * F(y, y + left) > hi:
            return
        visit(risk-1, left-1, s * F(risk-1, risk),
              greenwood + F(1, risk * (risk-1)))
        visit(risk-1, left, s, greenwood)

    visit(n, deaths, F(1), F(0))
    return pairs


def log_intervals(s, g):
    z = NormalDist().inv_cdf(0.975)
    delta = z * sqrt(float(g))
    return float(s) * exp(-delta), min(1, float(s) * exp(delta))


def log_matches(pairs, lower, upper):
    lo_ci = tuple(map(float, printed_bin(lower, 1)))
    hi_ci = tuple(map(float, printed_bin(upper, 1)))
    return sum(lo_ci[0] <= a <= lo_ci[1] and hi_ci[0] <= b <= hi_ci[1]
               for a, b in (log_intervals(s, g) for s, g in pairs))


def analyze_curve(risk_tab, point, ci):
    n, y = risk_tab[0], risk_tab[2]
    lo, hi = printed_bin(point, 1)
    cap = n-ceil(n*lo)
    candidates = []
    for deaths in range(cap, -1, -1):
        all_pairs = aggregate_at_fixed_deaths(n, deaths, y, (lo, hi))
        jointly_match = log_matches(all_pairs, *ci)
        candidates.append({'deaths_through_60': deaths,
                           'km_greenwood_pairs_in_point_bin': len(all_pairs),
                           'pairs_also_in_both_log_greenwood_ci_bins': jointly_match})
        if jointly_match:
            break
    assert candidates[-1]['pairs_also_in_both_log_greenwood_ci_bins'] > 0
    return {
        'risk_at_0_30_60_90_120_months': risk_tab, 'printed_60m_OS_percent': point,
        'printed_60m_OS_CI_percent': ci, 'ceiling_through_60_point_only': cap,
        'ceiling_full_with_60m_risk_point_only': cap+y,
        'log_greenwood_sensitivity': candidates,
        'ceiling_full_with_60m_risk_log_greenwood': candidates[-1]['deaths_through_60']+y,
    }


def zhao_joint_6m(total, printed):
    """Aggregate risk-state feasibility; return only number of feasible splits."""
    windows = tuple(printed_bin(p, digits) for p, digits in printed)

    @lru_cache(None)
    def group_possible(r, s, low, high):
        if s < low:
            return False
        if s <= high:
            return True
        return bool(r and (group_possible(r-1, s, low, high)
                           or group_possible(r-1, s*F(r-1, r), low, high)))

    @lru_cache(None)
    def joint(a, b, sa, sb, s):
        vals = (sa, sb, s)
        if any(v < w[0] for v, w in zip(vals, windows)):
            return False
        if all(v <= w[1] for v, w in zip(vals, windows)):
            return True
        n = a+b
        return bool((a and (joint(a-1, b, sa, sb, s)
                            or joint(a-1, b, sa*F(a-1, a), sb, s*F(n-1, n))))
                    or (b and (joint(a, b-1, sa, sb, s)
                               or joint(a, b-1, sa, sb*F(b-1, b), s*F(n-1, n)))))

    group_count = joint_count = 0
    for a in range(1, total):
        b = total-a
        if group_possible(a, F(1), *windows[0]) and group_possible(b, F(1), *windows[1]):
            group_count += 1
            joint_count += joint(a, b, F(1), F(1), F(1))
        joint.cache_clear()
    return {'total': total, 'separate_subgroups_possible_splits': group_count,
            'separate_pooled_value_possible': group_possible(total, F(1), *windows[2]),
            'joint_subgroups_plus_pooled_possible_splits': joint_count}


curves = {'I': analyze_curve([25, 6, 1, 1, 0], 46.1, [27.7, 76.6]),
          'II_IV': analyze_curve([37, 5, 1, 1, 1], 21.0, [10.7, 41.4])}
n_all, n_follow, deaths = 80, 62, 48
surgery_total = [40, 29, 3, 1, 7]
surgery_types_known = [44, 28, 1]
regimen_counts = [11, 10, 9, 8, 6, 5, 5, 4, 3, 3]
control = aggregate_at_fixed_deaths(10, 4, 6, printed_bin(60, 1))
assert control == {(F(3, 5), F(1, 15))}
known_stage = [25, 3, 19, 15]
assert sum(known_stage) == n_follow
assert sum(surgery_total) == n_all
assert sum(regimen_counts) + 18 == 82
assert sum(surgery_types_known) + 3 == 76
assert 62 + 18 == n_all
output = {
    'JGO_2024': {
        'field_counts': {'all': n_all, 'published_cases': 62, 'institutional_cases': 18,
                         'historical_articles': 33, 'figure_1_quantitative_studies': 34,
                         'stage_I_II_III_IV': known_stage, 'stage_status_unknown': 18},
        'survival_results_5': {'printed_follow_up': [62, 76],
                               'follow_up_percent_on_80': pct(n_follow, n_all),
                               'printed_disease_deaths': [48, 66.7],
                               'percent_deaths_on_62_72_80': [pct(deaths, n) for n in (62,72,80)],
                               'candidate_denominators_48_and_66_7_nearest_1dp': compatible_denominators(deaths, 66.7, 1, deaths, n_all),
                               'candidate_denominators_62_and_76_nearest_integer_62_to_100': compatible_denominators(n_follow, 76, 0, n_follow, 100)},
        'figure_2': {'by_stage': curves,
                     'maximum_full_OS_events_point_only': sum(g['ceiling_full_with_60m_risk_point_only'] for g in curves.values()),
                     'maximum_full_OS_events_if_log_greenwood': sum(g['ceiling_full_with_60m_risk_log_greenwood'] for g in curves.values())},
        'surgical_results_4_and_discussion': {
            'number_of_operations_1_2_3_4_unknown': surgery_total,
            'multiple_surgeries_known': sum(surgery_total[1:4]),
            'multiple_among_73_percent': pct(sum(surgery_total[1:4]), 73),
            'among_all_80_percent_if_all_7_unknown_multiple': pct(sum(surgery_total[1:]), n_all),
            'printed_two_type_percentages': [55.0, 35.0],
            'two_type_percentages_of_73_known_types': [pct(x, 73) for x in surgery_types_known[:2]],
            'two_type_percentages_of_80': [pct(x, n_all) for x in surgery_types_known[:2]]},
        'controls': {'recurrence_percent': pct(49, 62), 'regimen_occurrences': sum(regimen_counts) + 18,
                     'four_printed_regimen_fraction_percentages': [pct(x, 82) for x in regimen_counts[:4]],
                     'synthetic_no_censor_log_greenwood_CI_percent':
                         [round(100*x,8) for x in log_intervals(F(3,5), F(1,15))]}},
    'Zhao_2024': {
        'published_pooled_6_month_os_percent_English': 65.8,
        'conditional_common_KM_full_partition_6m': {
            'Chinese_65_9_n15': zhao_joint_6m(15, [(80,0), (53.6,1), (65.9,1)]),
            'English_65_8_n15_if_I_and_II_III_exhaust_frame': zhao_joint_6m(15, [(80,0), (53.6,1), (65.8,1)]),
            'Chinese_65_9_n16_sensitivity': zhao_joint_6m(16, [(80,0), (53.6,1), (65.9,1)]),
            'English_65_8_n16_sensitivity_if_exhaustive': zhao_joint_6m(16, [(80,0), (53.6,1), (65.8,1)]),
            'synthetic_complete_4_6_split_group_75_50_pooled_60':
                         zhao_joint_6m(10, [(75,0), (50,0), (60,0)]),
        },
        'follow_up_total': 15, 'pathology_total': 16, 'calcium_elevated_measured': [3, 6],
        'published_pooled_os_6_12_24_months_percent': [65.9,45.1,22.6],
        'published_staged_6_month_os_percent': [80,53.6]},
}
assert output['JGO_2024']['figure_2']['maximum_full_OS_events_point_only'] == 44
assert output['JGO_2024']['figure_2']['maximum_full_OS_events_if_log_greenwood'] == 41
if __name__ == '__main__':
    print(json.dumps(output, ensure_ascii=False, sort_keys=True, indent=2))
