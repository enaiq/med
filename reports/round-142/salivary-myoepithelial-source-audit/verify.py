#!/usr/bin/env python3
"""Recalculate public aggregates; no individual records or network."""
from fractions import Fraction as Q
from math import erfc, floor, log, sqrt
from statistics import NormalDist
import json

Z = NormalDist().inv_cdf(.975)
def fmt(x): return round(float(x), 12)
def rounding(p): return Q(1, 2 * 10**p)
def pct(n,d): return fmt(100*Q(n,d))

def wald(hr, lo, hi, decimals):
    # All estimates supplied to this check exceed one.
    h, l, u = map(Q,(hr,lo,hi))
    qh, ql, qu = map(rounding,decimals)
    s = log(u/l)/(2*Z)
    s_min = log((u-qu)/(l+ql))/(2*Z)
    s_max = log((u+qu)/(l-ql))/(2*Z)
    w = lambda b, sig: erfc(log(b)/(sqrt(2)*sig))
    return {"se":fmt(s), "se_max":fmt(s_max), "p":fmt(w(h,s)),
            "p_outer_interval":[fmt(w(h+qh,s_min)),fmt(w(h-qh,s_max))]}

year_before = [[55,54],[69,43],[36,33]]
year_after = [[38,40],[48,42],[19,23]]
before_n,after_n = [sum(map(sum,y)) for y in (year_before,year_after)]
valid_before = [sum(c) for c in zip(*year_before[1:])]
n_before,n_after = sum(c[1] for c in year_before),sum(c[1] for c in year_after)
max_before_ss = (n_before-1)*Q('10.35')**2
min_after_full_ss = (n_after-1)*Q('18.05')**2
max_after_complete = 1+floor(max_before_ss/Q('18.05')**2)
max_rounded_hr = Q('1.005')
min_rounded_lower_ci = Q('1.005')
min_wald_geom_center = sqrt(float(min_rounded_lower_ci*Q('1.035')))

known_grade = 245-109
printed_grade = [32,57,24,2]
implied_unknown_grade_row = known_grade-sum(printed_grade[:3])
# An exact 0.1 percentage point nearest-rounding envelope.
grade_target = (Q('16.85'),Q('16.95'))
literal_grade_possible_denominators = sum(grade_target[0]<=200/Q(n)<grade_target[1] for n in range(2,246))
disease_deaths = 80
small_distinct_n = printed_grade[-1]
cimax = wald('6.57','1.84','23.4',[2,2,1])["se_max"]

assert sum(printed_grade)+109==224 and implied_unknown_grade_row==23
assert literal_grade_possible_denominators==0 and round(pct(23,known_grade),1)==16.9
assert valid_before==[105,76] and before_n==290 and after_n==210
assert sum(year_before[0])==109 and sum(year_after[0])==78
assert max_after_complete==43 and n_after-max_after_complete==62
assert min_after_full_ss>max_before_ss and min_wald_geom_center>max_rounded_hr
assert cimax < 1/sqrt(small_distinct_n)
assert wald('3.78','1.11','12.8',[2,2,1])["p_outer_interval"][0]>.01
zhao_recur = wald('3.336','0.998','11.150',[3,3,3])
zhao_sstate = wald('4.727','1.185','18.850',[3,3,3])
assert zhao_recur["p_outer_interval"][0]>.05
assert round(zhao_sstate["p"],3)==.028
assert sum([13,9,1])==23 and round(erfc(sqrt(2.232/2)),3)==.135

out = {
    "xiao2016_citation_control": {
        "ncdb_total":473, "source_grade_mean_months_high_low":[67,114],
        "pulled_aggregate_percentages": {"node":18.7,"distant":4.5,"three_year_survival":73,"five_year_survival":64}},
    "ni2015_citation_control": {"total_eligible":23,"group_counts":[13,9,1],
        "paired_published_5year_rfs_percent":[55.6,80.0],"published_chi2":2.232,
        "two_group_chi2_p_at_printed_precision":fmt(erfc(sqrt(2.232/2)))},
    "zhao2019_source_controls": {
        "table_1_major_gland_survival_status_comparator":zhao_sstate,
        "table_2_major_gland_local_recurrence":zhao_recur,
        "table_2_major_gland_local_recurrence_printed_p":0.045},
    "luo2022": {
        "year_rows_before":year_before,"year_rows_after":year_after,"n_before":before_n,"n_after":after_n,
        "earlier_years_before":sum(year_before[0]),"earlier_years_after":sum(year_after[0]),
        "eligible_counts_if_2010_forward":valid_before,"max_one_to_one_pairs_no_replacement_if_2010_forward":min(valid_before),
        "cs_size_same_unweighted_subset": {"max_ss_before":fmt(max_before_ss),
               "min_ss_if_complete_after":fmt(min_after_full_ss),
               "max_n_observed_after":max_after_complete,
               "min_n_unobserved_after_if_full105_group_count":n_after-max_after_complete},
        "table_2_postmatch_multivariable_size": {"reported_hr":1.0,"reported_ci":[1.01,1.04],"reported_p":.08,
               "rounded_hr_outer_upper":fmt(max_rounded_hr),"rounded_lower_endpoint_outer_lower":fmt(min_rounded_lower_ci),
               "conditional_log_symmetric_center_outer_lower":fmt(min_wald_geom_center)}},
    "liu2022": {
        "cohort_n":245, "published_grade_partition_sum":sum(printed_grade)+109,
        "known_grade_if_unknown_count_correct":known_grade,
        "grade_count_closing_total":implied_unknown_grade_row,
        "grade_closing_percentage":pct(implied_unknown_grade_row,known_grade),
        "denominators_with_literal_two_and_16_9_percent":literal_grade_possible_denominators,
        "n1_same_table_percent":pct(14,180),
        "undifferentiated_os_univariate": {**wald('6.57','1.84','23.4',[2,2,1]),
               "se_lower_with_literal_two":fmt(1/sqrt(small_distinct_n)),
               "se_lower_with_80_deaths_and_literal_two":fmt(1/sqrt(small_distinct_n-Q(small_distinct_n**2,disease_deaths)))},
        "moderately_differentiated_os_univariate":wald('3.78','1.11','12.8',[2,2,1])},
    "wu2024_same_disease_denominator_control": {
         "events_and_n":[[29,42],[7,42],[9,42]],
         "percent":[pct(k,42) for k in (29,7,9)]}
}
print(json.dumps(out, ensure_ascii=False, sort_keys=True,indent=2,allow_nan=False))
