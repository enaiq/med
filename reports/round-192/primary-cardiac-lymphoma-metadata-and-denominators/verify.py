#!/usr/bin/env python3
"""Replay the published aggregate-count and formal-metadata checks."""
import json
import math
from fractions import Fraction as F


def interval_pct(text):
    decimals = len(text.split(".")[-1]) if "." in text else 0
    mid = F(text)
    half = F(1, 2 * 10**decimals)
    return (mid - half, mid + half)


def shares_fit(numer, denom, printed):
    lo, hi = interval_pct(printed)
    return lo <= F(100 * numer, denom) < hi


def candidates(numer, printed, cap):
    return [d for d in range(max(1, numer), cap + 1) if shares_fit(numer, d, printed)]


def all_count_solutions(cap, printed):
    return [[x, d] for d in range(1, cap + 1) for x in range(d + 1)
            if shares_fit(x, d, printed)]


def compare_2x2(a, b, c, d):
    n = a + b + c + d
    dr = (a + b) * (c + d) * (a + c) * (b + d)
    z = abs(a * d - b * c)
    x = n * z**2 / dr
    y = n * max(0.0, z - n / 2)**2 / dr
    r, col = a + b, a + c
    denom = math.comb(n, r)

    def mass(k):
        return F(math.comb(col, k) * math.comb(n - col, r - k), denom)

    support = range(max(0, r - (n - col)), min(r, col) + 1)
    tail = sum((mass(k) for k in support if mass(k) <= mass(a)), start=F(0))
    return {
        "Pearson_chi2": x, "Pearson_p_df1": math.erfc(math.sqrt(x / 2)),
        "Yates_chi2": y, "Yates_p_df1": math.erfc(math.sqrt(y / 2)),
        "Fisher_two_sided_p": float(tail),
    }


def main():
    groups = [8, 5, 22, 24]
    printed = ["13.3", "8.3", "36.7", "40.0"]
    denom_by_group = [candidates(x, t, 121) for x, t in zip(groups, printed)]
    common = sorted(set(denom_by_group[0]).intersection(*denom_by_group[1:]))
    assert sum(groups) == 59 and common == [60]
    assert candidates(19, "50", 44) == [38]
    zhao_one_year_solutions = all_count_solutions(26, "24.1")
    assert not zhao_one_year_solutions
    assert all_count_solutions(66, "95.24") == [[20,21], [40,42], [60,63]]
    age = compare_2x2(17, 18, 20, 11)
    b_binary = compare_2x2(34, 1, 29, 2)
    b_printed = compare_2x2(34, 0, 29, 3)
    symptom = compare_2x2(13, 22, 20, 11)
    assert round(b_binary["Pearson_chi2"], 2) == 0.49

    results = {
        "zhuang_121_and_59": {
            "outcome_group_counts": groups,
            "sum_of_counts": sum(groups),
            "printed_outcome_group_pct": printed,
            "pct_using_59": [float(F(100 * x, 59)) for x in groups],
            "individual_denominator_options": denom_by_group,
            "common_denominator_options": common,
            "av_block_within_ecg_abnormality_pct": 1900 / 44,
            "av_block_denominator_compatible_with_50_pct": candidates(19, "50", 44),
            "two_neighbor_category_pct": [1300 / 44, 300 / 44],
            "ultrasound_size_pct_candidate_frames": {"all_ultrasound_112": 3700 / 112,
                                                    "positive_ultrasound_100": 37,
                                                    "111_alternative": 3700 / 111},
        },
        "zhao_table1_and_abstract": {
            "crude_9_of_26_pct": 900 / 26,
            "any_integer_fraction_pct_24_1_up_to_26": zhao_one_year_solutions,
            "displayed_summary_headers": [15, 11],
            "month_as_numerator_age_totals": [7 + 8, 6 + 5],
            "month_as_numerator_survival_total": 6 + 3,
        },
        "nanjing_66": {
            "abstract_95_24_pct_count_options_up_to_66": all_count_solutions(66, "95.24"),
            "table1_B_cell_pct": 6300 / 66,
            "table2_column_sizes": [35, 31],
            "table2_printed_label_sums": [34 + 0, 29 + 3],
            "table2_age_comparison": age,
            "table2_B_cell_vs_complement_assuming_header_totals": b_binary,
            "table2_printed_histology_cells_as_2x2": b_printed,
            "table2_B_symptom_comparison": symptom,
        },
    }
    print(json.dumps(results, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
