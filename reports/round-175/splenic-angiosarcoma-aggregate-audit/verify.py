#!/usr/bin/env python3
"""Verify only published aggregate arithmetic. Python 3 standard library."""
from fractions import Fraction as F
import json
from math import erfc, log, sqrt
from statistics import NormalDist


def rd(v):
    return round(float(v), 10)


def two_extrema_sumsq(a, b, mu, n):
    return (a-mu)**2 + (b-mu)**2 + (a+b-2*mu)**2/(n-2)


def decimal_round_solutions_fixed_numerator(x, hundredths_pct):
    lo = F(x*20000, 2*hundredths_pct+1)
    hi = F(x*20000, 2*hundredths_pct-1)
    return [rd(lo), rd(hi)], [k for k in range(int(lo)+1, int(hi)+1) if lo<k<=hi]


def pearson_2x2(a, b, c, d):
    n = a+b+c+d
    stat = F(n*(a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))
    return {"statistic": rd(stat), "df": 1, "two_group_p": rd(erfc(sqrt(float(stat)/2)))}


def run():
    n = 9
    mlo,mhi = F("52.95"),F("53.05")
    alo,ahi = F("36.5"),F("37.5")
    blo,bhi = F("71.5"),F("72.5")
    # Across this box dQ/da<0, dQ/db>0 and dQ/dmu<0 (see report).
    min_ss_expanded = two_extrema_sumsq(ahi, blo, mhi, n)
    se_upper = sqrt((mhi-alo)*(bhi-mhi)/(n-1))

    totals = [s for s in range(n*37,n*72+1) if n*mlo<=s<n*mhi]
    assert totals == [477]
    total = totals[0]
    k,rem = divmod(total-37-72,n-2)
    # Discrete convex minimum, reported only as a sum of squared deviations.
    min_ss_integer = F(37*37+72*72+(n-2-rem)*k*k+rem*(k+1)**2)-F(total**2,n)
    sample_expanded = sqrt(min_ss_expanded/(n-1))
    sample_integer = sqrt(min_ss_integer/(n-1))
    population_integer = sqrt(min_ss_integer/n)
    assert sample_expanded > 8.25 and se_upper < 8.15 and population_integer > 8.25

    tot, surgery, chemo, neither = 48, 38, 29, 9
    implied_both = surgery+chemo-(tot-neither)
    assert implied_both == 28 and implied_both!=22

    lo,hi,hr = F(".77"),F("4.04"),F(".18")
    half = F(".005")
    center = sqrt(lo*hi)
    se_beta = log(float(hi/lo))/(2*NormalDist().inv_cdf(.975))
    wald_p = erfc(abs(log(center))/se_beta/sqrt(2))
    assert lo-half-(hr+half)==F(".58")
    assert round(wald_p,2)==0.18

    rupture_window, valid = decimal_round_solutions_fixed_numerator(65,5911)
    assert valid==[]
    year = pearson_2x2(14,18,14,64)
    sex = pearson_2x2(15,26,13,56)
    assert round(year["two_group_p"],3)==.005 and round(sex["two_group_p"],3)==.039

    return {
      "Dai_age_display": {
        "n": n, "minimum_sumsq_for_expanded_sample_bound": rd(min_ss_expanded),
        "minimum_sample_sd_with_rounded_endpoints_and_mean": rd(sample_expanded),
        "maximum_standard_error_of_mean_with_rounded_endpoints": rd(se_upper),
        "integer_age_mean_compatible_sum_count":len(totals),
        "minimum_integer_sumsq":rd(min_ss_integer),
        "minimum_sample_sd_if_exact_integer_ages":rd(sample_integer),
        "minimum_population_sd_if_exact_integer_ages":rd(population_integer),
        "same_abstract_control_3_of_9_percent":rd(F(300,9)),
      },
      "Lei_public_marginal_counts": {
        "same_cohort_conditional_union":tot-neither,
        "inferred_intersection_under_published_48_and_labels":implied_both,
        "reported_combined_in_survival_paragraph":22,
        "surgery_table_vs_survival_paragraph":[surgery,29],
        "table_yes_percents":[rd(F(100*surgery,tot)),rd(F(100*chemo,tot))],
      },
      "Lei_age_cox_row": {
        "printed_ci_lower_minus_printed_hr":rd(lo-hr),
        "minimum_gap_with_rounding":rd(lo-half-hr-half),
        "conditional_log_wald_center":rd(center),
        "conditional_log_wald_center_envelope":[rd(sqrt((lo-half)*(hi-half))),rd(sqrt((lo+half)*(hi+half)))],
        "two_sided_conditional_wald_p_from_ci":rd(wald_p),
        "se_from_reported_ci":rd(se_beta),
      },
      "Li_aggregate_and_reused_rupture_rate": {
        "printed_sex_totals_abstract_and_results":[61+49,69+41],
        "published_rupture_figure":59.11,
        "ruptures_65_of_110_percent":rd(F(6500,110)),
        "integer_denominator_interval_left_open":rupture_window,
        "compatible_integer_denominators":valid,
        "paper_printed_period_splits":[[33,77],[32,78]],
        "controls_pearson_sex":sex,
        "controls_pearson_period":year,
      },
    }


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, ensure_ascii=False))
