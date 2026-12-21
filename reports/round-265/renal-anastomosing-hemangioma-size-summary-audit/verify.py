from decimal import Decimal
import json

d = Decimal
range_low, range_high = map(d, ("14", "28"))
stat_printed = d("20")
iqr_low, iqr_high = map(d, ("14", "28"))
subgroup_median = d("13")
other_subgroup_q3 = d("30")
half = d("0.5")
minimum_q3_excess = (other_subgroup_q3 - half) - (range_high + half)
assert stat_printed == d("20")
assert (range_low, range_high) == (iqr_low, iqr_high)
assert subgroup_median < range_low < range_high < other_subgroup_q3
assert minimum_q3_excess == 1
assert 37 + 68 == 105 <= 124
assert 103 <= 105
print(json.dumps({
    "journal_fields": {
        "abstract_printed_tumor_size_label": "mean (range)",
        "results_prose_label": "median with stated range",
        "table_2_label": "median (IQR)",
        "repeated_values_mm": [20, 14, 28],
        "local_center_n": 14,
        "pooled_paper_n_including_center": 124,
        "table_2_comparison_n": 105,
        "table_2_comparison_split_n": [37, 68],
        "table_2_size_row_n": 103
    },
    "same_pool_range_bound": {
        "published_range_min_mm": int(range_low),
        "table_2_esrd_median_mm": int(subgroup_median),
        "printed_median_below_claimed_min_mm": int(range_low - subgroup_median),
        "published_range_max_mm": int(range_high),
        "table_2_non_esrd_q3_mm": int(other_subgroup_q3),
        "printed_q3_above_claimed_max_mm": int(other_subgroup_q3 - range_high),
        "minimum_q3_gap_allowing_each_printed_value_half_mm": str(minimum_q3_excess)
    }
}, indent=2))
