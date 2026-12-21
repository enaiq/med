#!/usr/bin/env python3
"""Published aggregate-only checks; Python standard library."""
from fractions import Fraction as F
import json

def interval_from_printed(number):
    decimals = len(number.split(".")[-1]) if "." in number else 0
    p, half = F(number), F(1, 2 * 10**decimals)
    return p - half, p + half

def counts_from_printed_percent(number, total):
    low, high = interval_from_printed(number)
    feasible = [i for i in range(total + 1) if low <= F(100*i, total) < high]
    assert feasible == list(range(feasible[0], feasible[-1] + 1))
    return [feasible[0], feasible[-1]]

def labelled_rows(values, n):
    labels = ('PA', 'ME', 'ACC', 'AC', 'PLGA', 'other_benign', 'other_malignant')
    ranges = {label: counts_from_printed_percent(p, n) for label,p in zip(labels,values)}
    bounds = [sum(x[i] for x in ranges.values()) for i in (0,1)]
    return dict(values=values, percent_sum=float(sum(map(F, values))), counts=ranges,
                sum_range=bounds, exhaustive_same_pool_possible=bounds[0] <= n <= bounds[1])

n, residual, origin = 8423, 628, 6982
delta = n - residual
common = ['46.4','11.46','10.2','2.4','1.2']
body, caption = labelled_rows(common+['8.7','5.0'],n), labelled_rows(common+['18.8','9.4'],n)
assert delta == 7795 and delta-origin == 813
assert not body["exhaustive_same_pool_possible"]
assert caption["exhaustive_same_pool_possible"]
lo_year, hi_year = interval_from_printed('2')
lo_mo, hi_mo = interval_from_printed('47')
print(json.dumps({
  'citation_denominator':{'pooled_n':n,'published_after_source_removed':residual,'implied_source_removed':delta,'source_all_tumors':origin,
                          'excess_over_source_all_tumors':delta-origin,'min_residual_if_only_source_removed':n-origin,
                          'within_primary_n_rounding_condition_minor_tumor_counts':counts_from_printed_percent('28',origin),
                          'source_sex_counts_sum':3593+3389},
  'pooled_categories':{'group_n':n,'body':body,'caption_text':caption,'difference_in_percentage_points':[10.1,4.4]},
  'adult_followup':{'n':20,'cohort_age_range_years':[32,85],'point_gap_months':47-2*12,
                    'nearest_whole_year_to_month_interval':[float(12*lo_year),float(12*hi_year)],
                    'nearest_whole_month_interval':[float(lo_mo),float(hi_mo)],
                    'lower_gap_months':float(lo_mo-12*hi_year)}
}, indent=2,ensure_ascii=False,sort_keys=True))
