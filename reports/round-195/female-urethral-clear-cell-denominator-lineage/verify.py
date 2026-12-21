"""Replay aggregate rounding and intersection bounds for the R195 evidence package."""
import json
from fractions import Fraction as F


def pct(k, n):
    return float(100 * F(k, n))


def compatible_integer_ratios(value, max_n):
    low, high = F(2 * value - 1, 2), F(2 * value + 1, 2)
    return [[k, n] for n in range(1, max_n + 1) for k in range(n + 1)
            if low <= 100 * F(k, n) < high]


def overlap(n, a, b):
    return [max(0, a + b - n), min(a, b)]


def subgroup_event_ranges(n, subgroup_sizes, events):
    return {str(m): overlap(n, m, events) for m in subgroup_sizes}


# Oliva–Young abstract: cohort lesions and conclusion, plus one-lesion-per-person
# interpretation stated separately in the report. Alternates are arithmetic only.
lesions, diverticular_lesions, women = 19, 12, 18
reported_pct = 56
compatible = compatible_integer_ratios(reported_pct, lesions)
assert compatible == [[5, 9], [9, 16], [10, 18]]
assert all(k != diverticular_lesions for k, _ in compatible)
assert not any(n == lesions for _, n in compatible)
compatible_with_fixed_twelve_any_n = [
    d for d in range(diverticular_lesions, 200)
    if F(111, 2) <= 100 * F(diverticular_lesions, d) < F(113, 2)
]
assert not compatible_with_fixed_twelve_any_n
assert 100 * F(diverticular_lesions, 21) > F(113, 2)
assert 100 * F(diverticular_lesions, 22) < F(111, 2)

# Published Zeng marginal counts. The sex-by-site table is intentionally absent.
total, urethra, female, recurrence, death = 9, 5, 8, 3, 2
lower, upper = overlap(total, urethra, female)
possible_female_urethral_sizes = list(range(lower, upper + 1))
assert possible_female_urethral_sizes == [4, 5]
rec = subgroup_event_ranges(total, possible_female_urethral_sizes, recurrence)
dead = subgroup_event_ranges(total, possible_female_urethral_sizes, death)
assert rec == {"4": [0, 3], "5": [0, 3]}
assert dead == {"4": [0, 2], "5": [0, 2]}

# Independent positive controls: Oliva outcome coverage and Zheng site totals.
oliva_outcome_categories = [6, 4, 3]
assert sum(oliva_outcome_categories) == 13
zheng_site_counts = [21, 12, 1]
assert sum(zheng_site_counts) == 34

results = {
    "oliva_young": {
        "diverticular_lesion_pct_of_all_lesions": pct(diverticular_lesions, lesions),
        "conditional_pct_if_each_diverticular_tumor_a_distinct_woman_out_of_18": pct(diverticular_lesions, women),
        "all_integer_ratios_rounding_to_printed_56_pct_for_denominator_at_most_19": compatible,
        "fixed_numerator_12_nearest_denominator_candidates_and_pct": {
            "21": pct(diverticular_lesions, 21), "22": pct(diverticular_lesions, 22)
        },
        "fixed_numerator_12_integer_denominator_solution_count": len(compatible_with_fixed_twelve_any_n),
        "followup_category_check_n": sum(oliva_outcome_categories)
    },
    "zeng": {
        "all_urinary_tract": total,
        "urethral_lesions_pct_of_all": pct(urethra, total),
        "female_urethral_count_bounds_under_shared_nine_person_frame": [lower, upper],
        "event_count_bounds_if_same_frame_and_groups_are_subsets": {
            "recurrences_by_female_urethral_group_size": rec,
            "deaths_by_female_urethral_group_size": dead
        },
        "recurrence_or_death_count_bounds_if_both_marginal_counts_are_from_same_frame": [
            max(recurrence, death), min(total, recurrence + death)
        ]
    },
    "zheng": {
        "multi_site_positive_control_total": sum(zheng_site_counts),
        "urethral_pct_of_all": pct(zheng_site_counts[0], 34)
    }
}
print(json.dumps(results, ensure_ascii=False, indent=2))
