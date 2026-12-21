#!/usr/bin/env python3
"""Recompute published cohort-level fields; no external inputs or packages."""
import json
from fractions import Fraction as F


def tenths_pct(m, n):
    """Return tenths of one percentage point using nearest-half-up."""
    return (F(1000*m, n)+F(1, 2)).__floor__()


def denom_candidates(m, published_tenths):
    lower = (F(published_tenths)-F(1, 2))/1000
    upper = (F(published_tenths)+F(1, 2))/1000
    limit = (F(m)/lower).__floor__()
    return [n for n in range(m, limit+1) if lower <= F(m, n) < upper]


def frac(numer, denom):
    return {"count": numer, "denominator": denom,
            "percent": round(100*numer/denom, 9),
            "nearest_0_1_percent": tenths_pct(numer, denom)/10}


n_yi, low_yi, high_yi = 62, 29, 33
ranks = [n_yi//2, n_yi//2+1]
assert low_yi + high_yi == n_yi and low_yi < min(ranks)
median_boundary = {
    "published_count": n_yi, "published_range_years": [26, 71],
    "published_medians_years": {"both_abstracts": 47, "section_1_1": 46},
    "published_at_most_60": low_yi, "published_above_60": high_yi,
    "published_above_60_fraction": frac(high_yi, n_yi),
    "central_one_based_ranks": ranks,
    "first_rank_above_60_if_published_split": low_yi+1,
    "central_values_both_strictly_above_years": 60,
    "median_strictly_above_years": 60,
    "median_if_whole_years_at_least": 61,
    "any_abstract_or_section_1_1_median_fits_published_split": False,
}

n_w, detected_w, population_w = 135, 137, 5089
site_w = {"left": frac(60, n_w), "right": frac(65, n_w),
          "bilateral": frac(10, n_w)}
assert sum(row["count"] for row in site_w.values()) == n_w
assert tenths_pct(60, n_w) == 444 and tenths_pct(65, n_w) == 481
assert tenths_pct(10, n_w) == 74
assert detected_w-2 == n_w
assert 114+21 == n_w and tenths_pct(114, n_w) == 844
d_b = denom_candidates(10, 52)
d_m = denom_candidates(21, 256)
assert d_b == [191, 192, 193, 194] and d_m == [82]
numerators_52 = [i for i in range(n_w+1) if tenths_pct(i, n_w) == 52]
assert numerators_52 == [7]
result = {
    "yi_p606_section_1_1": median_boundary,
    "weng_section_3_1_and_table_1": {
        "published_eligible_denominator": n_w,
        "published_age_range_years": [19, 82],
        "published_bilateral_prose_percent": 5.2,
        "published_bilateral_table_percent": 7.4,
        "site_fractions": site_w,
        "bilateral_exact_percent_minus_prose_pp": round(100*10/n_w-5.2, 9),
        "bilateral_denom_candidates_nearest_0_1_percent": d_b,
        "bilateral_numerator_candidates_at_135": numerators_52,
        "published_staging_counts": [114, 21],
        "published_staging_percentages": [84.4, 25.6],
        "published_staging_counts_sum": 114+21,
        "published_staging_percentages_sum": 110.0,
        "staging_fractions_if_same_135": [frac(114, n_w), frac(21, n_w)],
        "second_staging_exact_percent_minus_prose_pp": round(100*21/n_w-25.6, 9),
        "second_staging_denom_candidates_nearest_0_1_percent": d_m,
        "flow_and_rounding_control": {
            "initial_screen": population_w, "identified": detected_w,
            "excluded": 2, "included": n_w,
            "identified_fraction": frac(detected_w, population_w),
            "included_fraction": frac(n_w, population_w),
        }
    }
}
print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False))
