#!/usr/bin/env python3
"""Round 193: aggregate deficit and survival bounds from the public source."""
from fractions import Fraction as F
import json


def floor(x):
    return x.numerator // x.denominator


def main():
    total, serum_known, serum_pos = 50, 17, 12
    serum_missing = total - serum_known
    over_85_total_min = floor(F(85, 100) * total) + 1
    over_85_missing_min = over_85_total_min - serum_pos

    os_n, death_total = 43, 12
    printed_os = F("73.8") / 100
    print_half_unit = F(1, 2000)
    os_lower_edge = printed_os - print_half_unit
    death_upper_by_24 = floor(os_n * (1 - os_lower_edge))
    upper_os_if_all_deaths_by_24 = F(os_n - death_total, os_n)
    assert death_upper_by_24 < death_total
    assert over_85_missing_min == 31

    scope = {}
    for label, a, k, i, j in [
        ("size_gt_5", 27, 36, 21, 29),
        ("adjacent_involvement", 20, 49, 17, 41),
        ("distant_metastasis", 13, 48, 12, 40),
    ]:
        scope[label] = {
            "table_1_positive": a, "table_1_total": k,
            "endpoint_table_positive": i, "endpoint_table_total": j,
            "conditional_decrease_positive_if_nested": a - i,
            "conditional_decrease_negative_if_nested": (k - a) - (j - i),
        }
    r = {
        "test_label": {
            "PAP_PSAP_tissue_tested": 18,
            "PAP_PSAP_positive_in_abstract_and_table_1": 1,
            "PSAP_positive_if_literal_all_negative_discussion": 0,
            "nearby_PSA_tissue_positive_of_tested": [0, 36],
            "CA125_tissue_observed_positive_of_tested": [20, 24],
            "CA125_tissue_quoted_Guo_source_positive_of_tested": [4, 4],
        },
        "serum_CA125": {
            "known": serum_known, "observed_positive": serum_pos,
            "observed_rate_percent": float(100 * F(serum_pos, serum_known)),
            "missing": serum_missing,
            "possible_full_cohort_rate_percent": [float(100 * F(serum_pos, total)),
                float(100 * F(serum_pos + serum_missing, total))],
            "minimum_positive_among_missing_for_strictly_above_85_percent": over_85_missing_min,
        },
        "reported_OS_43": {
            "death_count_at_last_followup": death_total,
            "two_year_KM_printed_percent": float(printed_os * 100),
            "two_year_rounding_lower_edge_percent": float(os_lower_edge * 100),
            "maximum_deaths_by_month_24": death_upper_by_24,
            "minimum_deaths_after_month_24": death_total - death_upper_by_24,
            "max_KM_survival_percent_if_all_12_deaths_by_month_24": float(100 * upper_os_if_all_deaths_by_24),
            "minimum_gap_pp_for_all_12_deaths_by_month_24": float(100 * (os_lower_edge - upper_os_if_all_deaths_by_24)),
        },
        "public_table_scope": scope,
    }
    print(json.dumps(r, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
