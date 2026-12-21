from decimal import Decimal, ROUND_HALF_UP
import json

men, sex_known, printed_younger = 17, 26, 14


def percent(n, d, places):
    return (Decimal(n) * 100 / Decimal(d)).quantize(
        Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP
    )


male_positive_control = percent(men, sex_known, 1)
as_male_count = percent(printed_younger, men, 1)
as_all_sex_known = percent(printed_younger, sex_known, 1)
printed_young_percent = Decimal("53.8")
eligible_male_numerators = [
    n for n in range(men + 1) if percent(n, men, 1) == printed_young_percent
]
assert male_positive_control == Decimal("65.4")
assert as_male_count == Decimal("82.4")
assert as_all_sex_known == printed_young_percent
assert not eligible_male_numerators
print(json.dumps({
    "jinings_publication_review": {
        "previous_reports_nominal": 24,
        "local_adults_n": 3,
        "local_adult_age_range_years": [40, 56],
        "previous_reports_with_complete_data_as_printed": 21,
        "sex_label_counts": [men, sex_known],
        "sex_label_male_percent_reproduced": str(male_positive_control),
        "age_under_50_printed_n": printed_younger,
        "age_under_50_printed_percent": str(printed_young_percent),
        "percentage_using_printed_male_count": str(as_male_count),
        "percentage_using_full_sex_known_denominator": str(as_all_sex_known),
        "compatible_integer_numerators_with_male_denominator_17": eligible_male_numerators
    },
    "nanjing_adult_comparator": {
        "n": 3,
        "adult_age_range_years": [43, 57]
    }
}, indent=2))
