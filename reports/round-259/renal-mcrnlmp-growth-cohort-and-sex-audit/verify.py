"""Offline checks based only on published aggregate cells."""
from math import comb, erfc, sqrt
import json

full = {"simple": (11, 746), "complex": (22, 419),
        "cyst_with_tumour": (43, 355)}
high = {"simple": (30, 197), "complex": (38, 107)}
excess = {k: high[k][0] - full[k][0] for k in high}
assert sum(p[1] for p in full.values()) == 1520
assert sum(p[0] for p in full.values()) == 76
assert sum(p[1] for p in high.values()) == 304
assert sum(p[0] for p in high.values()) == 68
assert sum(excess.values()) == 35

# Table 1 column totals from the exhaustive pathology count rows.
n1, n2 = 1132 + 33, 312 + 43
a, b, c, d = 675, n1 - 675, 180, n2 - 180
n = a + b + c + d
D = (a + b) * (c + d) * (a + c) * (b + d)
delta = abs(a * d - b * c)
pearson = n * delta ** 2 / D
yates = n * max(0.0, delta - n / 2) ** 2 / D
numerator = lambda x: comb(a + c, x) * comb(b + d, n1 - x)
observed = numerator(a)
lo = max(0, n1 - (b + d))
hi = min(n1, a + c)
fisher = sum(numerator(i) for i in range(lo, hi + 1)
             if numerator(i) <= observed) / comb(n, n1)
results = {
    "tianjin_numbers_are_positive_cases_then_total": {
        "whole_cohort": full, "growth_at_least_2_cm_per_year": high,
        "high_group_excess_over_full_if_same_image_categories": excess,
        "sum_excess": sum(excess.values())
    },
    "tianjin_table_1_male_by_printed_columns": {
        "counts_male_not_male": [[a, b], [c, d]], "printed_p": "0.72",
        "pearson_two_sided_p": format(erfc(sqrt(pearson / 2)), ".8f"),
        "yates_two_sided_p": format(erfc(sqrt(yates / 2)), ".8f"),
        "fisher_two_sided_p": format(fisher, ".8f")
    },
    "guangzhou_adult_cohort": {
        "enrolled": 21, "age_years": [22, 61],
        "chinese_cases_discovered_on_checkup": 13,
        "chinese_remaining_cases": 8,
        "chinese_count_sum": 13 + 8
    }
}
print(json.dumps(results, ensure_ascii=False, indent=2))
