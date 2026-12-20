#!/usr/bin/env python3
"""Offline audit of explicit thymic neuroendocrine tumor aggregates."""
from fractions import Fraction as F
from math import ceil, erfc, log, sqrt
from statistics import NormalDist
import json


def available_km(n):
    """Exact KM ordinates: common entry, individual unweighted events/censors."""
    current = {F(1)}
    all_ordinates = current.copy()
    for r in range(n, 0, -1):
        current = current | {v * F(r-1, r) for v in current}
        all_ordinates |= current
    return all_ordinates


def p_bounds(shown, decimals):
    mid = F(shown) / 100
    half = F(1, 200 * 10**decimals)
    return max(F(0), mid - half), mid + half


def km_test(n, shown, decimals):
    vals = available_km(n)
    lo, hi = p_bounds(shown, decimals)
    found = sorted(v for v in vals if lo <= v < hi)
    below = max((v for v in vals if v < lo), default=None)
    above = min((v for v in vals if v >= hi), default=None)
    return dict(n=n, total_ordinates=len(vals), matches_n=len(found),
                matching_ordinates=[str(v) for v in found],
                closest_below=str(below) if below is not None else None,
                closest_above=str(above) if above is not None else None)


def risk_upper(n, shown, decimals):
    _, hi = p_bounds(shown, decimals)
    return n * hi // 1


def age_wald():
    point, lo, hi = 0.968, 0.880, 1.065
    delta = 0.0005
    events, cohort = 11, 22
    q = NormalDist().inv_cdf(.975)
    se = log(hi/lo)/(2*q)
    se_max = log((hi+delta)/(lo-delta))/(2*q)
    b = log(point)
    b_abs_bounds = [abs(log((lo-delta)/(point+delta))),
                    abs(log((hi+delta)/(point-delta)))]
    # Taylor bound at the ordinary partial-likelihood MLE, with nuisance
    # fixed at its fitted values. Profiling can only decrease the LR drop.
    lr_max_at_rounded_endpoints = events/4 * max(b_abs_bounds)**2
    assert se_max < 2/sqrt(cohort) < 2/sqrt(events)
    assert lr_max_at_rounded_endpoints < q*q
    return dict(printed_hr=point, printed_ci=[lo,hi],
                printed_p=.501,
                wald_p_using_displayed_center=round(erfc(abs(b)/se/sqrt(2)),8),
                wald_ci_implied_se=round(se,10),
                maximum_implied_se_with_rounding=round(se_max,10),
                minimum_se_11_binary_events=round(2/sqrt(events),10),
                minimum_se_22_binary_events=round(2/sqrt(cohort),10),
                required_binary_events_at_least=ceil(4/se_max**2),
                profile_lr_upper_11_events_for_widest_rounded_endpoint=round(lr_max_at_rounded_endpoints,10),
                chi2_df1_95=round(q*q,10))


def main():
    g9, g13 = km_test(9, '73.4', 1), km_test(13, '73.4', 1)
    assert (g9['total_ordinates'], g13['total_ordinates']) == (134, 1361)
    assert g9['matches_n'] == 0 and g13['matching_ordinates'] == ['105/143']
    assert km_test(9,'0.00',2)['matches_n'] == km_test(13,'0.00',2)['matches_n'] == 1
    printed = risk_upper(9,'73.4',1) + risk_upper(13,'0.00',2)
    swapped = risk_upper(13,'73.4',1) + risk_upper(9,'0.00',2)
    pooled = risk_upper(22,'45.5',1)
    assert (printed, swapped, pooled) == (6,9,10)
    result = dict(
        song_5y_grade=dict(printed_poorly_differentiated_pct=73.4,
                           printed_well_differentiated_pct=0.0,
                           n9= g9, n13= g13, low_group_rate_check_if_swapped_pct=round(100*105/143,8),
                           printed_hr_poor_vs_well=51.074),
        song_after_5y_risk=dict(printed_survived_longer_n=10, printed_groups_upper_n=printed,
                              swapped_groups_upper_n=swapped, pooled_rate_upper_n=pooled),
        song_age=age_wald(),
        wang_dfs=dict(r0_n=7, printed_5y_dfs_pct=66.7, printed_median_months=60,
                      if_nearest_integer_median_may_follow_5y_until_month=60.5,
                      minimum_drop_after_5y_pct=float((p_bounds('66.7',1)[0]-F(1,2))*100),
                      tested_interval=(60.0,60.5)),
        wang_group_arithmetic=dict(printed_one_of_five_pct=60.0,
                                  recomputed_one_of_five_pct=float(F(1,5)*100),
                                  r0_among_13_surgery_pct=round(float(F(7,13)*100),8),
                                  remaining_6_among_13_pct=round(float(F(6,13)*100),8),
                                  abstract_reported_r0_pct=53.5, abstract_reported_r2_pct=46.2),
        wang_grades_OS_printed_p=dict(results=.028, discussion=.006),
        domestic_controls=dict(pumch_2016_surgical_n=26, pumch_2022_all_n=104,
                               pumch_2022_all_followed_n=99, pumch_2022_surgical_followed_n=92,
                               fujian_all_n=21, fujian_followed_n=20, fujian_aggregate_deaths=12,
                               fujian_aggregate_surviving=8, zhengzhou_carcinoid_n=25,
                               zhengzhou_typical_n=1, zhengzhou_atypical_n=24))
    print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
