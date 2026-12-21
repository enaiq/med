"""Reproduce the outcome-denominator check from four printed aggregate cells."""
import json
from fractions import Fraction as F

POOL = 93
CELLS = {
    "no_evidence_of_disease": (59, 67),
    "died_of_disease": (14, 17),
    "alive_with_metastases": (5, 6),
    "died_other_causes": (9, 10),
}

count_total = sum(a for a, _ in CELLS.values())
replay = {}
for label, (count, printed) in CELLS.items():
    exact = F(100 * count, count_total)
    near = [n for n in range(count, POOL + 1)
            if F(printed) - F(1, 2) <= F(100 * count, n) < F(printed) + F(1, 2)]
    trunc = [n for n in range(count, POOL + 1)
             if F(printed) <= F(100 * count, n) < F(printed + 1)]
    replay[label] = {
        "count": count,
        "printed_pct": printed,
        "pct_if_denominator_is_sum_of_printed_counts": round(float(exact), 6),
        "compatible_integer_denominators_nearest_percent": near,
        "compatible_integer_denominators_truncated_percent": trunc,
    }

first = replay["no_evidence_of_disease"]
second = replay["died_of_disease"]
assert count_total == 87
assert first["compatible_integer_denominators_nearest_percent"] == [88]
assert second["compatible_integer_denominators_nearest_percent"] == [81, 82, 83, 84]
common_near = sorted(set.intersection(*[
    set(v["compatible_integer_denominators_nearest_percent"]) for v in replay.values()
]))
common_trunc = sorted(set.intersection(*[
    set(v["compatible_integer_denominators_truncated_percent"]) for v in replay.values()
]))
assert not (common_near or common_trunc)
print(json.dumps({
    "literature_compilation_total": POOL,
    "sum_of_four_printed_outcome_counts_not_asserted_as_actual_followup_n": count_total,
    "reported_cells": replay,
    "common_rounded_denominator": common_near,
    "common_truncated_denominator": common_trunc,
    "independent_xijing_adult_upper_tract_and_bladder_site_scope": {
        "n": 7, "age_range_years": [65, 73], "bladder": 3, "renal_pelvis": 4,
        "all_sites_pure": 3, "all_sites_mixed": 4,
    },
}, indent=2))
