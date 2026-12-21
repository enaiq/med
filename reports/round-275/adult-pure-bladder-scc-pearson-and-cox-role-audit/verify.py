"""Replay the published aggregate counts, and compare printed model roles."""
import json
import math
from fractions import Fraction as F

N = (236, 60, 16)
raw = {
    "male": ((177, 48, 10), "8.92", "0.012"),
    "stage_III_IV": ((88, 29, 8), "12.64", "0.002"),
    "lymph_node_positive": ((38, 13, 5), "9.11", "0.011"),
    "lymphovascular_invasion_positive": ((26, 11, 3), "8.93", "0.012"),
}


def pearson(counts):
    p = F(sum(counts), sum(N))
    expected_yes = [n * p for n in N]
    expected_no = [n * (1 - p) for n in N]
    chi = sum((F(y) - e) ** 2 / (n * p * (1 - p))
              for y, e, n in zip(counts, expected_yes, N))
    return float(chi), [round(float(e), 8) for e in expected_yes + expected_no]


table = {}
for field, (yes, chi, p) in raw.items():
    computed, expected = pearson(yes)
    p_reported_chi = math.exp(-float(chi) / 2)  # 2 df
    p_computed = math.exp(-computed / 2)
    assert f"{p_reported_chi:.3f}" == p
    assert f"{p_computed:.3f}" != p
    table[field] = {
        "published_positive": yes,
        "complement_under_same_denominators": [n - y for n, y in zip(N, yes)],
        "published_chi_square": chi,
        "published_p": p,
        "p_for_published_chi_square_df2": round(p_reported_chi, 8),
        "replayed_pearson_chi_square_df2": round(computed, 8),
        "replayed_pearson_right_tail_p": round(p_computed, 8),
        "minimum_expected_cell_count_under_pearson": min(expected),
    }

matched = {
    "UCSD_and_pure_UC": ["1.52", "1.18", "1.96", "0.002"],
    "pure_SCC_and_pure_UC": ["1.78", "1.25", "2.54", "0.001"],
}
full = {
    "UCSD_and_pure_UC": ["1.52", "1.18", "1.96", "0.002"],
    "pure_SCC_and_pure_UC": ["1.78", "1.25", "2.54", "0.001"],
}
identical = sum(a == b for key, cells in matched.items() for a, b in zip(cells, full[key]))
assert identical == 8

print(json.dumps({
    "institutional_inclusion_age": ">18 years",
    "table1_columns_pure_UC_UCSD_pure_SCC": N,
    "table1_replays": table,
    "matched_OS_printed_values_HR_CI_low_CI_high_P": matched,
    "full_cox_OS_printed_values_HR_CI_low_CI_high_P": full,
    "identical_reported_cells": identical,
}, indent=2))
