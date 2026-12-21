"""Replay published aggregate counts."""
import json
from fractions import Fraction

shandong_people, shandong_lesions = 7, 8
ningbo_people, ningbo_lesions = 15, 15
well_demarcated, ultrasound_pool = 4, 6
category_counts = (2, 2, 1, 1)

# Each included participant contributes at least one included lesion.
maximum_by_people = {
    n: shandong_lesions - (shandong_people - n)
    for n in range(1, shandong_people + 1)
}
lower_people = min(n for n, maximum in maximum_by_people.items()
                   if maximum >= ultrasound_pool)
share = 100 * Fraction(well_demarcated, ultrasound_pool)
assert sum(category_counts) == ultrasound_pool
assert maximum_by_people[1] == 2 and lower_people == 5
assert format(float(share), ".1f") == "66.7"

print(json.dumps({
    "imaging_series": {
        "shandong_people": shandong_people,
        "shandong_lesions": shandong_lesions,
        "ningbo_people": ningbo_people,
        "ningbo_lesions": ningbo_lesions,
        "ningbo_excess_people": ningbo_people - shandong_people,
        "ningbo_excess_lesions": ningbo_lesions - shandong_lesions
    },
    "shandong_ultrasound_same_pool_condition": {
        "printed_examined_people_if_total": 1,
        "aggregate_lesions": ultrasound_pool,
        "maximum_lesions_if_one_examined_person": maximum_by_people[1],
        "minimum_people_for_six_lesions": lower_people,
        "printed_well_demarcated_lesions": well_demarcated,
        "computed_percentage_one_decimal": format(float(share), ".1f"),
        "printed_category_counts": category_counts,
        "sum_crude_category_counts": sum(category_counts)
    }
}, ensure_ascii=False, indent=2))
