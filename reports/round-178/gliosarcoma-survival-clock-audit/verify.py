#!/usr/bin/env python3
"""Aggregate-only consistency checks; Python 3 standard library."""
from fractions import Fraction as Q
from decimal import Decimal
import json


def as_rounding_limits(displayed):
    x=Q(displayed)
    places=max(0,-Decimal(displayed).as_tuple().exponent)
    margin=Q(1,2*10**places)
    return x-margin,x+margin


def crude_pairs(percent, max_denominator):
    lo,hi=as_rounding_limits(percent)
    return [[k,n] for n in range(1,max_denominator+1) for k in range(n+1)
            if lo<=Q(100*k,n)<hi]


def crude_k_in_fixed_n(percent,n):
    return [k for k,den in crude_pairs(percent,n) if den==n]


def output_percent(x,n):
    return round(float(Q(100*x,n)),9)


def check_median_clock(n, printed_median, printed_one_year_rate):
    low_m,up_m = as_rounding_limits(printed_median)
    rate_low,rate_high = as_rounding_limits(printed_one_year_rate)
    threshold=Q(12)
    bound_days=Q(366,30)
    survivors=crude_k_in_fixed_n(printed_one_year_rate,n)
    assert len(survivors)==1
    known=survivors[0]
    # KM factors before a death cannot exceed their complete follow-up analogue.
    cap=(n-1)//2
    required_unresolved=max(0,n-known-cap)
    assert low_m>bound_days and rate_high<Q(50)
    return {
       "initial_n":n,"published_median_months":float(printed_median),
       "median_month_rounding_envelope":[float(low_m),float(up_m)],
       "reported_one_year_survival_percent":float(printed_one_year_rate),
       "one_year_survival_percent_rounding_envelope":[float(rate_low),float(rate_high)],
       "survival_upper_envelope_gap_to_50_pp":float(Q(50)-rate_high),
       "typical_twelve_month_clock_median_delay_at_least":float(low_m-threshold),
       "wide_units_bound_366_days_over_30_day_month_months":float(bound_days),
       "wide_units_median_delay_at_least":float(low_m-bound_days),
       "compatible_crude_numerator_in_fixed_group":known,
       "latest_median_time_if_same_os_and_first_crossing":float(threshold),
       "at_most_this_many_deaths_by_12_if_S12_is_above_one_half":cap,
       "minimum_nonconfirmed_by_12_if_crude_count_and_median_beyond_12":required_unresolved,
    }


def run():
    en6=as_rounding_limits("8.8")
    month12=as_rounding_limits("39.4")
    first_34 = crude_pairs("8.8",34)
    assert not crude_pairs("8.8",33) and first_34==[[3,34]]
    assert crude_k_in_fixed_n("78.8",33)==[26]
    assert crude_k_in_fixed_n("39.4",33)==[13]
    assert crude_k_in_fixed_n("46.2",26)==[12]
    assert crude_k_in_fixed_n("26.9",26)==[7]
    a=check_median_clock(33,"14","39.4")
    b=check_median_clock(26,"12.5","46.2")
    assert a["minimum_nonconfirmed_by_12_if_crude_count_and_median_beyond_12"]==4
    assert b["minimum_nonconfirmed_by_12_if_crude_count_and_median_beyond_12"]==2
    return {
       "PLA_2016_reported_English_Chinese_and_clock": {
         "n_total_abstract":43,"n_gross_total_abstract":33,"n_subtotal_abstract":10,
         "reported_six_month_chinese_percent":78.8,"reported_six_month_english_percent":8.8,
         "reported_twelve_month_both_percent":39.4,
         "bilingual_six_month_difference_pp":float(Q("78.8")-Q("8.8")),
         "minimum_English_forward_increase_pp_under_rounding":float(month12[0]-en6[1]),
         "crude_fixed_denominator_pairs_up_to_33_for_English_8_8":[],
         "first_compatible_crude_pair_for_English_8_8":first_34[0],
         "crude_chinese_and_twelve_month_percent":[output_percent(26,33),output_percent(13,33)],
         "subtotal_resection_time_controls":{"median_months":9,"six_percent":60,"twelve_percent":10},
         "gross_total_median_clock":a,
       },
       "Zhengzhou_2026_OS_PFS_clocks": {
         "whole_group_OS":b,
         "whole_group_PFS_positive_control":{"median_months":7.5,"twelve_percent":26.9,
            "compatible_crude_percent_7_of_26":output_percent(7,26)},
       },
    }


if __name__ == "__main__":
    print(json.dumps(run(), ensure_ascii=False, sort_keys=True, indent=2))
