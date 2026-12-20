"""Offline checks of public aggregate and bibliographic fields only. Python 3, stdlib."""
from fractions import Fraction as F
from math import erfc, sqrt
import json


def percentage(k, n):
    return round(float(F(100 * k, n)), 9)


def fhalf(v):
    return F(v, 2)


def chisq1_p(x):
    return erfc(sqrt(float(x) / 2))


han_abstract = {5: 75, 10: 56}
han_body_dss = {5: 75, 10: 63, 15: 59}
han_body_os = {5: 69, 10: 56, 15: 44}
han_min_gap = fhalf(2 * han_body_dss[10] - 1) - fhalf(2 * han_abstract[10] + 1)
assert han_min_gap == 6 and han_body_dss[5] == han_abstract[5]
assert han_body_os[10] == han_abstract[10] and han_body_os[5] != han_abstract[5]

wide, margin, intra = 105, 41, 2
met_total, met_wide, met_table_margin, met_body_margin = 20, 7, 15, 13
table_sum, body_sum = met_wide + met_table_margin, met_wide + met_body_margin
assert wide + margin + intra == 148
assert table_sum == 22 and body_sum == met_total
assert 8 + 7 == 15 and 129 + 13 + 6 == 148 and 100 + 48 == 148

chi_local = F("5.76")
chi_span = F("0.005")
body_p_limits = [chisq1_p(chi_local + chi_span), chisq1_p(chi_local - chi_span)]
assert all(round(p, 3) == .016 for p in body_p_limits)
assert body_p_limits[0] > .0015

zh_n_wide, zh_n_marg = 11, 23
zh_n = zh_n_wide + zh_n_marg
zh_size_wide, zh_size_marg = F("8.6"), F("17.2")
zh_time_wide, zh_time_marg = F("43.7"), F("75.3")
zh_size = (zh_n_wide * zh_size_wide + zh_n_marg * zh_size_marg) / zh_n
zh_time = (zh_n_wide * zh_time_wide + zh_n_marg * zh_time_marg) / zh_n
zh_p = chisq1_p(F(".9460"))
assert round(float(zh_size), 1) == 14.4 and round(float(zh_time), 1) == 65.1
assert round(zh_p, 4) == .3307
assert round(percentage(14, zh_n_marg), 1) == 60.9
assert round(percentage(8, zh_n_marg), 1) == 34.8

out = {
    "haniball": {
        "analysed_n": 160,
        "abstract_dss_percent_5_10yr": list(han_abstract.values()),
        "results_dss_percent_5_10_15yr": list(han_body_dss.values()),
        "results_os_percent_5_10_15yr": list(han_body_os.values()),
        "dss_10yr_printed_gap_pp": han_body_dss[10] - han_abstract[10],
        "dss_10yr_min_gap_pp_with_nearest_integer_rounding": int(han_min_gap),
        "local_recurrence_crude_percent": percentage(19, 160),
        "local_recurrence_reported_5_10yr_percent": [12.9, 14.3],
        "metastasis_crude_percent": percentage(52, 160),
        "metastasis_reported_5_10yr_percent": [34, 40],
    },
    "muratori": {
        "all_n": 148,
        "limb_n": 142,
        "grade_subgroup_n_low_high": [100, 48],
        "margin_partition_n": [wide, margin, intra],
        "metastasis_reported_total_n": met_total,
        "metastasis_table_subgroups_sum_n": table_sum,
        "metastasis_text_subgroups_sum_n": body_sum,
        "metastasis_table_subgroups_excess_n": table_sum - met_total,
        "marginal_metastasis_table_vs_text_percent_n41": [
            percentage(met_table_margin, margin), percentage(met_body_margin, margin)
        ],
        "metastasis_total_crude_percent": percentage(met_total, 148),
        "local_recurrence_positive_control_subgroups_sum_n": 8 + 7,
    },
    "machado": {
        "discussion_muratori_study_n": 48,
        "same_citation_primary_muratori_study_n": 148,
        "count_gap": 100,
        "original_local_rfs_hr": 9.34,
        "original_local_rfs_ci": [1.75, 49.68],
        "original_local_rfs_p_abstract": .001,
        "original_local_rfs_p_results": .016,
        "chi_square_df1_p_from_reported_5_76": round(chisq1_p(chi_local), 12),
        "chi_square_df1_p_range_from_rounding": [round(p, 12) for p in body_p_limits],
    },
    "zheng_positive_controls": {
        "all_n": zh_n,
        "wide_marginal_n": [zh_n_wide, zh_n_marg],
        "marginal_crude_local_recurrence_percent": percentage(14, zh_n_marg),
        "marginal_crude_metastasis_percent": percentage(8, zh_n_marg),
        "aggregate_weighted_largest_size_cm": round(float(zh_size), 9),
        "aggregate_weighted_followup_months": round(float(zh_time), 9),
        "printed_survival_chi_square_df1_upper_tail_p": round(zh_p, 12),
    },
}
print(json.dumps(out, indent=2, ensure_ascii=False))
