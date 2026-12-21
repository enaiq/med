"""R217 public aggregates: date-label deltas and rounding bounds."""
import json
from datetime import date
from decimal import Decimal, localcontext
from fractions import Fraction


def print_fraction(value, precision=8):
    with localcontext() as context:
        context.prec = 32
        return str((Decimal(value.numerator) / value.denominator).quantize(Decimal(10) ** -precision))


def round_band(shown_tenths):
    return Fraction(2 * shown_tenths - 1, 20), Fraction(2 * shown_tenths + 1, 20)


def matches(denominator, shown_tenths):
    lo, hi = round_band(shown_tenths)
    return [k for k in range(denominator + 1) if lo <= Fraction(100 * k, denominator) < hi]


def percentage(numerator, denominator):
    return print_fraction(Fraction(100 * numerator, denominator))


month_gap = (2024 - 2023) * 12 + (5 - 1)
lower_days = (date(2024, 5, 1) - date(2023, 1, 31)).days
assert month_gap == 16 and lower_days == 456

shown = [177, 39, 35, 38]
known_total = 155
fixed_results = [matches(known_total, v) for v in shown]
assert fixed_results == [[], [6], [], []]
joint_all = [d for d in range(1, known_total + 1) if all(matches(d, v) for v in shown)]
joint_38_39 = [d for d in range(1, known_total + 1) if matches(d, 38) and matches(d, 39)]
assert not joint_all and not joint_38_39
examples = [(26, 147), (6, 155), (5, 143), (5, 132)]
assert all(k in matches(d, v) for (k, d), v in zip(examples, shown))
assert matches(202, 139) == [28] and matches(202, 188) == [38]
assert matches(65, 938) == [61]

result = {
    "printed_clock": {
        "treatment_end_month": "2024-05",
        "followup_study_completion_month": "2023-01",
        "calendar_month_index_difference": month_gap,
        "closest_dates_days_difference": lower_days,
    },
    "reference_155": {
        "percent_labels": ["17.7", "3.9", "3.5", "3.8"],
        "same_155_matching_numerators": fixed_results,
        "all_four_shared_possible_denominators_at_most_155": joint_all,
        "shared_possible_denominators_for_3_8_and_3_9_at_most_155": joint_38_39,
        "smallest_grid_step_at_most_155_percentage_points": print_fraction(Fraction(100, 155)),
        "combined_3_8_and_3_9_rounding_band_width_percentage_points": "0.20",
        "separate_denominator_examples": [
            {"numerator": k, "denominator": d, "percent": percentage(k, d)} for k, d in examples
        ],
        "nearest_share_checks": {
            str(k): percentage(k, 155) for k in [5, 6, 27, 28]
        },
    },
    "source_controls": {
        "desai_metastasis": {"total_cases": 254, "site_endpoint_denominator": 202, "percent": percentage(28, 202)},
        "desai_recurrence_if_denominator_is_202": percentage(38, 202),
        "peking_minor_salivary_sites": percentage(61, 65),
        "peking_reported_OS_at_5_years_separate_endpoint": 93.8
    }
}
print(json.dumps(result, indent=2, sort_keys=True))
