#!/usr/bin/env python3
"""Recalculate explicit, published FH-RCC cohort aggregates offline."""
from fractions import Fraction as F
from math import comb, erfc, sqrt
import json


def fits(frac, shown, decimals=1):
    """Open upper bound for ordinary round-half-up of a percentage."""
    half = F(1, 2 * 10**decimals)
    p = 100 * frac
    return F(str(shown)) - half <= p < F(str(shown)) + half


def denominators(k, shown):
    return [n for n in range(max(1, k), 1001) if fits(F(k, n), shown)]


def pct(k, n):
    return round(float(F(100 * k, n)), 8)


def binary_stats(tp, fn, fp, tn):
    return dict(sensitivity_pct=pct(tp, tp+fn), specificity_pct=pct(tn, fp+tn),
                ppv_pct=pct(tp, tp+fp), npv_pct=pct(tn, fn+tn))


def two_by_two(a, b, c, d):
    n, r, s = a+b+c+d, a+b, a+c
    x = F(n * (a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))
    weights = [comb(s, i) * comb(n-s, r-i) for i in range(max(0, r-(n-s)),
                                                          min(r, s)+1)]
    observed = comb(s, a) * comb(n-s, r-a)
    fisher = F(sum(w for w in weights if w <= observed), comb(n, r))
    return dict(chi2=round(float(x), 10), pearson_p=round(erfc(sqrt(float(x)/2)), 10),
                fisher_two_sided_p=round(float(fisher), 10))


def followup():
    n, reverse_censor_max = 30, 10
    min_reaching_median = n - n//2 - reverse_censor_max
    cases = ((F(3), F(25), F(108)), (F(5,2), F(49,2), F(215,2)))
    out = []
    for lo, med, hi in cases:
        ordinary = ((n//2-1)*lo + 2*med + (n//2-2)*med + hi)/n
        broad = ((n//2)*lo + (n//2-1)*med + hi)/n
        rkm = ((n-min_reaching_median)*lo + (min_reaching_median-1)*med + hi)/n
        assert ordinary > F(755,100) and broad > F(755,100) and rkm > F(755,100)
        out.append(dict(input_bounds_months=list(map(float, (lo, med, hi))),
                        ordinary_median_mean_min_months=round(float(ordinary), 8),
                        at_least_half_mean_min_months=round(float(broad), 8),
                        reverse_km_mean_min_months=round(float(rkm), 8)))
    return dict(n=n, reported_mean_months=7.5, rounded_mean_upper=7.55,
                reverse_censor_max=reverse_censor_max,
                reverse_km_min_observations_reaching_median=min_reaching_median,
                exact=out[0], rounded=out[1])


def binary_rule_max():
    # States are (retained, 2SC-), (retained, 2SC+), (lost, 2SC-), (lost, 2SC+).
    # Vary over all *mathematically* allowed joint marginals, not observations.
    cases, controls, fh_cases, sc_cases, sc_controls = 16, 44, 10, 15, 25
    control = [controls-sc_controls, sc_controls, 0, 0]
    bound = []
    for both in range(max(0, fh_cases+sc_cases-cases), min(fh_cases, sc_cases)+1):
        pos = [cases-fh_cases-sc_cases+both, sc_cases-both, fh_cases-both, both]
        maxima, eligible = 0, 0
        for rule in range(16):
            test = [(rule >> i) & 1 for i in range(4)]
            fp = sum(i*j for i,j in zip(test, control))
            if fp == 0:
                eligible += 1
                maxima = max(maxima, sum(i*j for i,j in zip(test, pos)))
        assert maxima == fh_cases and eligible == 4
        bound.append(maxima)
    return dict(mathematical_joint_tables_checked=len(bound), boolean_rules_per_table=16,
                eligible_at_100_specificity_per_table=4, tp_upper=max(bound),
                sensitivity_upper_pct=pct(max(bound), cases),
                printed_sensitivity_pct=93.75, printed_specificity_pct=100.0)


def main():
    age_fh = binary_stats(10,6,0,44)
    age_sc = binary_stats(15,1,25,19)
    age_combo = binary_rule_max()
    assert age_sc['ppv_pct'] == 37.5 and age_combo['sensitivity_upper_pct'] == 62.5
    same_denom = sorted(set(denominators(16,'51.6')) & set(denominators(9,'29.0')))
    assert same_denom == [31]
    bmc = dict(T1_recomputed_pct=pct(16,30), T3_recomputed_pct=pct(9,30),
               WHO_ISUP_3_recomputed_pct=pct(16,30), exact_matches_up_to_1000=same_denom,
               low_grade_eosinophilic_one_of_30_pct=pct(1,30),
               printed_2_3_denoms_with_numerator_1=denominators(1,'2.3'),
               printed_ihc_sum_pct=float(F('67.7')+30+F('3.3')),
               integer_counts_in_30_for_67_7=[k for k in range(31) if fits(F(k,30),'67.7')],
               papillary_pct=pct(19,30), mixed_papillary_pct=pct(8,30),
               disclosed_previously_reported_n=16)
    male_prose, male_cells = two_by_two(10,6,31,13), two_by_two(9,7,31,13)
    positive = two_by_two(15,1,25,19)
    assert round(male_prose['pearson_p'],3) == 0.558
    assert round(male_cells['pearson_p'],3) == 0.302
    assert round(positive['pearson_p'],3) == 0.007
    out = dict(bmc_followup=followup(), bmc_pathology=bmc, aging_fh=age_fh, aging_2sc=age_sc,
                aging_combination=age_combo, printed_2sc_ppv_pct=35.0,
                aging_report_of_26_7_pct=dict(using_prose_fraction_4_of_11=pct(4,11),
                                               using_all_15_2sc_positive=pct(4,15)),
                comparison_2sc_pct=dict(consensus_en=100.0, aging_case_series=pct(15,16),
                                        muller_published=91.7, muller_compatible_22_of_24=pct(22,24)),
                aging_sex=dict(printed_p=.558, prose_counts=male_prose, table_counts=male_cells,
                               printed_positive_control_p=.007, positive_control_2sc=positive),
                pku_selection_reclassification_n=sum((7,2,2)),
                pku_selection_enrolled_n=sum((49,9,51)))
    print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == '__main__':
    main()
