"""Reconcile published aggregate counts and one-decimal age displays."""
from decimal import Decimal
import json

results = {"men": 8, "women": 11, "mean_age_years": "66.3"}
discussion = {"men": 8, "women": 9, "mean_age_years": "67.5"}
for values in (results, discussion):
    values["people_from_sex_counts"] = values["men"] + values["women"]

half_quantum = Decimal("0.05")
r = Decimal(results["mean_age_years"])
d = Decimal(discussion["mean_age_years"])
r_limits = [r - half_quantum, r + half_quantum]
d_limits = [d - half_quantum, d + half_quantum]
assert results["people_from_sex_counts"] == 19
assert discussion["people_from_sex_counts"] == 17
assert d_limits[0] > r_limits[1]
print(json.dumps({
    "jenei_abstract": {"people": 19, "tumours": 20},
    "jenei_results": results,
    "jenei_discussion": discussion,
    "results_minus_discussion_people": 19 - 17,
    "results_minus_discussion_women": results["women"] - discussion["women"],
    "discussion_minus_results_printed_mean_age_years": str(d - r),
    "ordinary_one_decimal_rounding_boundaries_years": {
        "results": [str(x) for x in r_limits],
        "discussion": [str(x) for x in d_limits],
        "minimum_gap_using_closed_relaxation": str(d_limits[0] - r_limits[1])
    },
    "changzhou_positive_control": {
        "adult_age_range_years": [45, 66],
        "women": 3, "men": 2, "people_sum": 3 + 2
    }
}, indent=2, ensure_ascii=False))
