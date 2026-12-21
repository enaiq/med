"""Reproduce the denominator check using published aggregate counts only."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as F
import json

k = 17
lower_pct, upper_pct = F("25.55"), F("25.65")
lower_n, upper_n = 100 * k / upper_pct, 100 * k / lower_pct
candidates = list(range(lower_n.numerator // lower_n.denominator + 1,
                        upper_n.numerator // upper_n.denominator + 1))
assert not candidates

def percent(num, den):
    return str((D(num) * D(100) / D(den)).quantize(D("0.1"), ROUND_HALF_UP))

assert 67 - 4 == 63 and 46 + 17 == 63
print(json.dumps({
    "shanghai_discussion_metastasis_printed_count": k,
    "shanghai_discussion_metastasis_printed_percent": "25.6",
    "integer_denominator_candidates": candidates,
    "denominator_lower_exclusive": format(float(lower_n), ".8f"),
    "denominator_upper_inclusive": format(float(upper_n), ".8f"),
    "counterfactual_percent_if_denominator_all_67": percent(k, 67),
    "shanghai_results_composite_followup": {"total": 63, "reported_events": 17,
                                           "others": 46, "percent": percent(k, 63)},
    "shanghai_published_baseline_distant_metastasis": 4,
    "shanghai_cox_n": 57,
    "tianjin_independent_adult_cohort": {"people": 11, "age_range_years": [23, 65],
                                        "female_male_ratio": "10:1"}
}, ensure_ascii=False, indent=2))
