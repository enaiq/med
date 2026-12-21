#!/usr/bin/env python3
"""Exact arithmetic on published aggregate fields; Python standard library."""
import json
from fractions import Fraction as F


def shown(n, N):
    """Percentage displayed to one decimal, expressed in tenths of a point."""
    return (F(1000*n, N)+F(1, 2)).__floor__()


def percent(n, N):
    return round(100*n/N, 9)


N = 223
sites = [
    ("C539_cervix_NOS", 561),
    ("C541_endometrium", 179),
    ("C559_uterus_NOS", 170),
    ("C549_corpus_uteri", 63),
    ("C542_myometrium", 18),
    ("C540_isthmus_uteri", 19),
]
counts = [[n for n in range(N+1) if shown(n, N) == t] for _, t in sites]
assert counts == [[125], [40], [38], [14], [4], []]
aggregate_shown = F(sum(t for _, t in sites), 10)
pad = len(sites)*F(1, 20)
assert aggregate_shown == 101 and aggregate_shown-pad > 100
first_five_sum = sum(x[0] for x in counts[:5])
remaining = N-first_five_sum
assert first_five_sum == 221 and remaining == 2
assert shown(4, N) == 18 and shown(5, N) == 22 and shown(2, N) == 9

# Minimax check independent of forcing the first five displays to agree.
# Margins are contiguous integer lists at fixed tolerance; disjoint categories
# with a possible unlisted remainder are feasible iff their minima fit in N;
# if exhaustive, additionally require that their maxima sum to at least N.
errors = [
    [abs(F(100*n, N)-F(t, 10)) for n in range(N+1)]
    for _, t in sites
]
thresholds = sorted({err for row in errors for err in row})


def feasible(tolerance, exhaustive):
    intervals = [[n for n, err in enumerate(row) if err <= tolerance]
                 for row in errors]
    if any(not a for a in intervals):
        return False
    if sum(a[0] for a in intervals) > N:
        return False
    return not exhaustive or sum(a[-1] for a in intervals) >= N


tol_disjoint = next(t for t in thresholds if feasible(t, False))
tol_partition = next(t for t in thresholds if feasible(t, True))
assert tol_disjoint == tol_partition == F(917, 2230)
assert 221+2 == N and 62074+N == 62297
result = {
    "ensor_results": {
        "adult_lower_age": 18,
        "uterine_group_denominator": N,
        "site_rows": [{"site_label": code, "percent_printed": t/10,
                       "integer_numerators_at_printed_precision": p}
                      for (code, t), p in zip(sites, counts)],
        "sum_of_six_printed_percent": float(aggregate_shown),
        "sum_lower_inclusive_after_one_decimal_rounding": float(aggregate_shown-pad),
        "sum_upper_exclusive_after_one_decimal_rounding": float(aggregate_shown+pad),
        "six_percentages_jointly_compatible_with_disjoint_sites": False,
        "first_five_unique_numerators_sum": first_five_sum,
        "records_remaining_if_first_five_follow_display": remaining,
        "isthmus_display_if_all_remaining_records_assigned_to_it": shown(remaining, N)/10,
        "nearest_count_bracket_for_isthmus_1_9_percent": [
            {"n": 4, "percent": percent(4, N), "display": shown(4, N)/10},
            {"n": 5, "percent": percent(5, N), "display": shown(5, N)/10},
        ],
        "least_possible_maximum_absolute_change_pp": {
            "six_disjoint_groups_allow_unlisted_remainder": float(tol_disjoint),
            "six_disjoint_and_exhaustive_groups": float(tol_partition),
            "exact_fraction_pp": str(tol_disjoint),
        },
        "table_1_denominator_positive_control": {"other": 62074, "uterus": 223,
                                                  "total": 62297},
    },
    "shi_adult_parent_group": {
        "age_range_years": [30, 78],
        "parent_group_n": 13,
        "location_counts_as_printed": {"ovary": 8, "uterus": 3, "cervix": 2},
        "location_counts_sum": 8+3+2,
        "parent_histology_counts": {"diffuse_large_B_cell": 12, "follicular": 1},
        "histology_counts_sum": 12+1,
        "followup_summary_as_printed": {
            "abstract_median_months": 31,
            "results_average_months": 31,
            "both_ranges_months": [0, 102],
        },
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
