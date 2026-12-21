#!/usr/bin/env python3
"""Replay published aggregate counts only; Python standard library."""
import json
from decimal import Decimal, ROUND_HALF_UP

D = Decimal

def share(k, n, places=2):
    return str((100 * D(k) / D(n)).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP))

n = 23
n_above_printed = 11
threshold = D("5.0")
median = D("5.2")
half_step = D("0.05")
middle_rank = (n + 1) // 2
at_or_below_from_published_count = n - n_above_printed
median_floor = median - half_step
required_above = n - middle_rank + 1
classes_bengbu = [11, 4, 2, 1, 1, 1, 1, 1, 1]
classes_cg = [6, 2, 1, 1, 1] # printed Results order
classes_cg_discussion_substitution = classes_cg[:]
classes_cg_discussion_substitution[2] = 2

assert at_or_below_from_published_count >= middle_rank
assert median_floor > threshold
assert required_above > n_above_printed
assert sum(classes_bengbu) == n
assert sum(classes_cg) == 11
assert sum(classes_cg_discussion_substitution) == 12

out = {
    "bengbu": {
        "adult_parent_n": n,
        "age_year_min": 28,
        "age_year_max": 92,
        "schwannoma_n": 4,
        "benign_classes_count_sum": sum(classes_bengbu),
        "ordinary_median_rank_1_based": middle_rank,
        "at_or_below_if_11_strictly_above": at_or_below_from_published_count,
        "at_or_below_if_11_at_or_above": at_or_below_from_published_count,
        "if_11_at_or_above_these_12_are_strictly_below": True,
        "median_upper_bound_given_11_strictly_above_cm": str(threshold),
        "one_decimal_half_up_median_lower_cm_inclusive": str(median_floor),
        "one_decimal_half_up_median_upper_cm_exclusive": str(median + half_step),
        "min_count_above_given_median_if_same_pool": required_above,
        "min_count_gap_if_same_pool": required_above - n_above_printed,
        "printed_count_share_pct_recomputed": share(n_above_printed, n),
        "minimum_above_share_pct_recomputed": share(required_above, n),
    },
    "chang_gung": {
        "pathology_total_recomputed": 11 + 3,
        "benign_group_n": 11,
        "benign_class_total_results": sum(classes_cg),
        "benign_class_total_if_only_discussion_para_count_substituted": sum(classes_cg_discussion_substitution),
        "benign_paraganglioma_share_pct_results": share(1, 11),
        "benign_paraganglioma_share_pct_discussion": share(2, 11),
        "schwannoma_share_pct_pathology_pool": share(6, 14),
        "schwannoma_share_pct_benign_pool": share(6, 11),
    },
}
print(json.dumps(out, ensure_ascii=True, indent=2, sort_keys=True))
