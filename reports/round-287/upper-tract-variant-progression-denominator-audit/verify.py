import json
from decimal import Decimal, ROUND_HALF_UP

def percentage(k, n, places="0.1"):
    score = Decimal(100 * k) / Decimal(n)
    return str(score.quantize(Decimal(places), rounding=ROUND_HALF_UP))

def compatible(k, n, t):
    # t is the printed percent in units of 0.1 percentage points.
    return (2 * t - 1) * n <= 2000 * k < (2 * t + 1) * n

def feasible(n_max, t):
    return [[k, n] for n in range(1, n_max + 1)
            for k in range(n + 1) if compatible(k, n, t)]

total, variant_n, progress_n, glandular_n = 519, 84, 185, 21
pure_n = total - variant_n
variant_candidates = feasible(variant_n, 634)
pure_candidates = feasible(pure_n, 301)
variant_fixed = [k for k, n in variant_candidates if n == variant_n]
pure_fixed = [k for k, n in pure_candidates if n == pure_n]
variant_max = max(k for k, n in variant_candidates)
pure_max = max(k for k, n in pure_candidates)
variant_via_total = progress_n - pure_fixed[0]
assert variant_fixed == [] and pure_fixed == [131] and variant_via_total == 54
assert (variant_max, pure_max, variant_max + pure_max) == (52, 131, 183)
assert percentage(variant_via_total, variant_n) == "64.3"

result = {
    "song_2024": {
        "reported_group_sizes": {"total": total, "variant": variant_n,
                                 "pure_by_subtraction": pure_n,
                                 "glandular_within_variant": glandular_n},
        "printed_progression": {"total_count": progress_n, "total_pct": "35.6",
                                "variant_pct": "63.4", "pure_pct": "30.1"},
        "whole_group_crude_percentage_assumption": {
            "glandular_within_variant_pct": percentage(glandular_n, variant_n),
            "progress_total_pct": percentage(progress_n, total),
            "variant_count_candidates_using_printed_pct": variant_fixed,
            "pure_count_candidates_using_printed_pct": pure_fixed,
            "variant_count_from_total_and_pure": variant_via_total,
            "variant_pct_from_total_and_pure": percentage(variant_via_total, variant_n)
        },
        "subset_crude_percentages_under_printed_group_caps": {
            "variant_max_count": variant_max,
            "variant_pairs_at_max_count": [p for p in variant_candidates if p[0] == variant_max],
            "pure_max_count": pure_max,
            "pure_pairs_at_max_count": [p for p in pure_candidates if p[0] == pure_max],
            "sum_max": variant_max + pure_max,
            "difference_from_printed_overall_count": progress_n - variant_max - pure_max
        }
    },
    "yuan_2019_different_cohort_control": {
        "age_range_years": [25, 89],
        "total": 806,
        "squamous_or_glandular_combined": 31,
        "combined_group_crude_pct_2_decimals": percentage(31, 806, "0.01"),
        "glandular_specific_count": None
    }
}
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
