"""Check published adult cohort and follow-up denominators."""
from fractions import Fraction
import json

total = 4
print_chinese, print_english = 4, 3
followup = [15, 25]
p1 = 100 * Fraction(print_chinese, total)
p2 = 100 * Fraction(print_english, total)
assert p1 - p2 == 25

print(json.dumps({
    "lian_2018_enrolled_adults": total,
    "lian_2018_enrolled_age_years": [37, 66],
    "lian_2018_chinese_abstract": {
        "patients_followed": print_chinese, "range_months": followup,
        "reported_progressions_among_followed": 0, "percent_of_enrolment": str(p1)
    },
    "lian_2018_english_abstract": {
        "patients_followed": print_english, "range_months": followup,
        "reported_progressions_among_followed": 0, "percent_of_enrolment": str(p2)
    },
    "difference_patients_chinese_minus_english": print_chinese - print_english,
    "difference_percentage_points_chinese_minus_english": str(p1 - p2),
    "chen_2016_independent_actual_citation": {
        "cited_by_lian_reference": 6, "enrolled_adults": 5,
        "age_range_years": [20, 55], "patients_followed": 5,
        "followup_range_months": [5, 84]
    }
}, ensure_ascii=False, indent=2))
