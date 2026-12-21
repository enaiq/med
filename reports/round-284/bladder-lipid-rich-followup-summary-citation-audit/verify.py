#!/usr/bin/env python3
"""Recompute descriptive status arithmetic, keeping follow-up labels separate."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction

n = 27
disease, living_with_disease, other_death = 16, 8, 3
assert disease + living_with_disease + other_death == n
pct = Decimal(100 * living_with_disease) / Decimal(n)
print(json.dumps({
    "same_cited_2010_pool": n,
    "original_abstract_followup_months_range": [6, 58],
    "original_abstract_followup_label": {"mean_months": 28},
    "TAU_2020_review_followup_label": {"median_months": 28},
    "TAU_2020_review_reported_OS_percent": 30,
    "original_abstract_status_counts": {
        "death_from_disease": disease, "alive_with_disease": living_with_disease,
        "death_from_other_causes": other_death
    },
    "alive_fraction_at_recorded_last_status": str(Fraction(living_with_disease, n)),
    "alive_percent_at_recorded_last_status": str(pct.quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP)),
    "nearest_integer_descriptive_percent": int(pct.quantize(Decimal("1"), rounding=ROUND_HALF_UP)),
    "interpretation": "Numerical agreement after rounding; not a reconstruction of a fixed-time OS estimate."
}, ensure_ascii=False, indent=2))
