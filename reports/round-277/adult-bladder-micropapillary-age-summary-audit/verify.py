"""Check the integer-year summary representation, using published aggregates."""
import json
from fractions import Fraction as F

n, low_age, high_age = 17, 41, 74
display, radius = F("63.9"), F("0.05")
lowest, highest = display - radius, display + radius


def matches(value):
    return lowest <= value < highest


possible_integer_medians = [a for a in range(low_age, high_age + 1) if matches(F(a))]
# Reserve one published minimum and one maximum. Every integer residual sum
# from (n-2)*low_age through (n-2)*high_age is then attainable.
sum_lo = low_age + high_age + (n - 2) * low_age
sum_hi = low_age + high_age + (n - 2) * high_age
possible_integer_totals_as_means = [
    s for s in range(sum_lo, sum_hi + 1) if matches(F(s, n))
]
assert n % 2 == 1 and not possible_integer_medians
assert possible_integer_totals_as_means == [1086, 1087]

print(json.dumps({
    "nanjing_printed_adult_n": n,
    "nanjing_printed_age_range_years": [low_age, high_age],
    "same_age_display_different_summary_labels": {"zh": "mean", "en": "median", "value": 63.9},
    "median_rank_if_odd_sample_and_integer_ages": (n + 1) // 2,
    "possible_integer_age_medians_displaying_63_9": possible_integer_medians,
    "possible_sums_if_integer_age_mean_displaying_63_9": possible_integer_totals_as_means,
    "followup_printed_both_abstracts": {"observed": 16, "lost": 1, "average_months": 33},
    "hangzhou_adult_scope_control": {"n": 8, "age_range_years": [63, 90], "male": 6, "female": 2},
}, indent=2))
