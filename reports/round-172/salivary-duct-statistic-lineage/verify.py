#!/usr/bin/env python3
"""Offline check of public table aggregates and printed statistical precision."""
import json
from math import erfc, exp, gamma, sqrt


def chi2_survival(w, df):
    start = 1 if df % 2 else 2
    x = w / 2
    value = erfc(sqrt(x)) if start == 1 else exp(-x)
    for k in range(start, df, 2):
        value += exp(-x) * x ** (k / 2) / gamma(k / 2 + 1)
    return value


def chi2_rounded(w, half, df):
    return {
        "printed_chi_squared": w,
        "degrees_of_freedom": df,
        "upper_tail_at_printed": chi2_survival(w, df),
        "upper_tail_with_print_precision": [chi2_survival(w + half, df),
                                            chi2_survival(max(0, w - half), df)],
    }


def coef_check(b, se, half_b, half_se, w, reported_p, hr, ci):
    from_coef = (b / se) ** 2
    extremes = [((abs(b) - half_b) / (se + half_se)) ** 2,
                ((abs(b) + half_b) / (se - half_se)) ** 2]
    return {
        "published_beta": b, "published_se": se, "published_wald": w,
        "published_p": reported_p, "published_hr": hr, "published_ci": ci,
        "one_coefficient_wald_from_beta_and_se": from_coef,
        "one_coefficient_wald_range_from_print_precision": extremes,
        "p_df1_from_published_wald": chi2_survival(w, 1),
        "p_df1_from_printed_beta_se": chi2_survival(from_coef, 1),
        "p_bounds_df1_from_printed_beta_se": [chi2_survival(extremes[1], 1),
                                             chi2_survival(extremes[0], 1)],
        "ordinary_exp_beta": exp(b),
        "ordinary_exp_beta_bounds": [exp(b - half_b), exp(b + half_b)],
        "ordinary_exp_beta_log_wald_ci": [exp(b - 1.96 * se), exp(b + 1.96 * se)],
    }


def row_count_range(p, n):
    """p: percentage multiplied by 100; e.g., 62.41% is 6241."""
    return [k for k in range(n + 1) if (2 * p - 1) * n <= 20000 * k < (2 * p + 1) * n]


# Printed log-rank statistics as literal two-decimal strings.
full = {"sex": "0.68", "age": "0.20", "surgical_margin": "6.83",
        "AJCC": "4.32", "histologic_type": "3.14", "PNI": "1.53",
        "LVI": "1.01", "ECE": "1.35", "treatment_category": "12.34"}
parotid = {"sex": "0.07", "age": "0.07", "surgical_margin": "6.93",
           "AJCC": "12.34", "histologic_type": "0.68", "PNI": "0.15",
           "LVI": "0.20", "ECE": "3.14", "treatment_category": "9.83",
           "tumor_diameter": "0.10", "nodal_dissection_group": "4.32"}
pairs = [{"full_table3_row": a, "parotid_table5_row": b, "printed_statistic": full[a]}
         for a in full for b in parotid if full[a] == parotid[b]]
w_trials = {
    "table3_sex": chi2_rounded(.68, .005, 1),
    "table3_margin_positive_control": chi2_rounded(6.83, .005, 1),
    "table3_treatment_omnibus": chi2_rounded(12.34, .005, 3),
    "table5_ajcc_min_four_displayed_categories": chi2_rounded(12.34, .005, 3),
    "table5_ajcc_if_all_six_displayed_categories_populated": chi2_rounded(12.34, .005, 5),
    "table5_sex_positive_control": chi2_rounded(.07, .005, 1),
    "table5_nodal_dissection_binary": chi2_rounded(4.32, .005, 1),
}
wald = {
    "table4_margin": coef_check(-.826, .49, .0005, .005, 2.842, .049, .438, [.17, 1.14]),
    "table4_ajcc": coef_check(1.58, .79, .005, .005, 4.000, .047, 4.75, [1.02, 22.12]),
    "table4_treatment_one_coefficient": coef_check(1.32, .53, .005, .005, 19.36, .001, 3.74, [1.31, 10.69]),
    "table6_ajcc_one_coefficient": coef_check(-1.15, .18, .005, .005, 6.367, .011, .47, [.01, 15.88]),
    "table6_treatment_wald_positive_control": coef_check(2.378, .905, .0005, .0005, 6.904, .009, 10.79, [1.83, 63.57]),
}
wald["table4_treatment_one_coefficient"]["p_from_printed_wald_if_global_df3"] = chi2_survival(19.36, 3)

ran_n = 266
stage3and4 = 35 + 125 + 10 + 26
positive_n = 32 + 123 + 5
full_nodes = {"clinical_N0": 100, "clinical_Nplus": positive_n, "clinical_Nx": 6,
              "registered_exam_count": 220, "exam_positive_count": 151}
rate_checks = {
    "downstream_clinical_suspicion_78_46_pct_counts_if_den_266": row_count_range(7846, ran_n),
    "downstream_pathologic_62_41_pct_counts_if_den_266": row_count_range(6241, ran_n),
    "source_table2_Nplus_over_all_pct": 100 * positive_n / ran_n,
    "source_table2_Nplus_known_N_pct": 100 * positive_n / (ran_n - 6),
    "source_table2_Nplus_and_Nx_combined_over_all_pct": 100 * (positive_n + 6) / ran_n,
    "source_table3_exam_positive_over_exam_count_pct": 100 * 151 / 220,
    "source_table3_exam_positive_over_all_pct": 100 * 151 / ran_n,
}
same_center_comparison = {
    "initial_cohort": [61, 61],
    "male": [55, 20 + 37],
    "parotid": [45, 16 + 27],
    "regional_node_metastasis": [35, 12 + 23],
    "distant_metastasis_as_published": [25, 7 + 16],
    "three_year_OS_pct": [58, 59.7],
    "five_year_OS_pct": [43.3, 35.2],
}
assert len(pairs) == 5 and all(entry["full_table3_row"] != entry["parotid_table5_row"] for entry in pairs)
assert not rate_checks["downstream_clinical_suspicion_78_46_pct_counts_if_den_266"]
assert rate_checks["downstream_pathologic_62_41_pct_counts_if_den_266"] == [166]
assert positive_n + 100 + 6 == ran_n
assert stage3and4 + 64 + 6 == ran_n
assert w_trials["table3_sex"]["upper_tail_with_print_precision"][1] < .5
assert wald["table4_margin"]["p_bounds_df1_from_printed_beta_se"][0] > .05
result = {
    "dong": {"table3_full_cohort_n": 61, "table5_parotid_subgroup_n": 45,
             "table3_table5_shared_log_rank_chi_square_values": pairs,
             "chi_square_upper_tails": w_trials, "wald_and_coefficient_checks": wald,
             "neck_group_p_labels": {"table5_OS": .049, "prose_DFS": .049, "prose_OS": .021},
             "de_novo_median_OS_and_reported_CI": [[33, 14.85, 51.15], [41, 14.85, 51.15]],
             "surgery_start_counts_as_published": {"overall": 61, "surgical": 59, "nonsurgical": 2},
             "identical_selected_baseline_margins_with_2022_PLA": [61, 45, 35]},
    "ran_and_hebei": {"source_total": ran_n, "printed_late_stage_prose_n": 161,
                      "table2_late_stage_total": stage3and4,
                      "results_late_stage_161_div_266_pct": 100 * 161 / ran_n,
                      "table2_late_stage_as_pct": 100 * stage3and4 / ran_n,
                      "source_node_count_margins": full_nodes, "citation_rate_checks": rate_checks},
    "two_PLA_reports_2022_then_2025": same_center_comparison,
}
print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))
