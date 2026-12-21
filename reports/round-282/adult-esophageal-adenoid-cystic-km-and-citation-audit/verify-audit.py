#!/usr/bin/env python3
"""Reproduce publication-level survival and test bounds; bibliography only."""
import json
import math
from decimal import Decimal as D
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
c = data["zhang_cohort"]
p = {int(month): D(prob) for month, prob in c["all_cause_survival_printed_pct"].items()}
eps = D(c["one_decimal_pct_half_display_unit"])
lo = max(month for month, val in p.items() if val - eps > 50)
hi = min(month for month, val in p.items() if val + eps < 50)
t = data["test"]
et = D(t["half_display_unit"])
tmax = abs(D(t["printed_t"])) + et
pmax = D(t["printed_p"]) + et
p_norm = math.erfc(float(tmax) / math.sqrt(2))
b = data["cited"]
out = {
    "same_curve_conditional_km": {
        "printed_median_months": c["median_months_printed"],
        "median_after_month": lo,
        "median_at_or_before_month": hi,
        "lower_survival_at_lower_bound_percent": str(p[lo] - eps),
        "upper_survival_at_upper_bound_percent": str(p[hi] + eps),
        "printed_median_within_conditional_interval": lo < c["median_months_printed"] <= hi,
        "outcome_count_total": sum(c["end_counts"].values()),
    },
    "same_ordinary_two_sided_student_t": {
        "max_abs_t_allowed_by_rounding_conservative": str(tmax),
        "max_p_allowed_by_rounding_conservative": str(pmax),
        "normal_limit_two_sided_p_lower_bound": round(p_norm, 10),
        "minimum_gap_from_printed_p_range": round(p_norm - float(pmax), 10),
    },
    "reference_identity": {
        "reference_numbers": [b["first_number"], b["second_number"]],
        "matching_bibliographic_fields": b["first_reference"] == b["second_reference"],
        "publisher_doi": b["publisher_doi"],
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
