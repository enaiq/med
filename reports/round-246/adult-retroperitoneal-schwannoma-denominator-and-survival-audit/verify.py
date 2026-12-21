#!/usr/bin/env python3
"""Verify paper-level proportions using only aggregate printed numbers."""
from decimal import Decimal, ROUND_HALF_UP
import json
D = Decimal

def pct(k, n, places):
    return (100*D(k)/D(n)).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)

n, k = 113, 20
printed = D("19.5")
lower = 100*D(k)/(printed + D("0.05"))
upper = 100*D(k)/(printed - D("0.05"))
candidates = [m for m in range(int(lower)+1,int(upper)+1) if pct(k,m,1)==printed]

assert not candidates
assert pct(k,n,1)==D("17.7")
assert pct(k,n,0)==D("18")
assert upper<103 and lower>102

out={
    "jin_adult_benign": {
        "parent_n": n,
        "benign_neurilemmoma_n": k,
        "one_decimal_percent": str(pct(k,n,1)),
        "two_decimal_percent": str(pct(k,n,2)),
        "whole_percent": str(pct(k,n,0)),
        "denominator_interval_lower_exclusive_approx": str(lower.quantize(D("0.0001"),rounding=ROUND_HALF_UP)),
        "denominator_interval_upper_inclusive_approx": str(upper.quantize(D("0.0001"),rounding=ROUND_HALF_UP)),
        "ordinary_one_decimal_compatible_integer_denominators": candidates,
        "candidate_adjacent_n102_pct_1dp": str(pct(k,102,1)),
        "candidate_adjacent_n103_pct_1dp": str(pct(k,103,1)),
    },
    "changhai_source_scope": {
        "parent_n": 84,
        "age_range_years": [23,58],
        "other_pathology_layer_printed": 3,
        "survival_at_5_years_pct_printed_in_both": 100,
    },
    "qingdao_independent_adult_source": {
        "parent_n": 59,
        "age_range_years": [23,77],
        "benign_primary_n": 44,
        "os_labels_years": [1,3,5],
        "os_pct_printed": [100,100,100],
    }
}
print(json.dumps(out,indent=2,sort_keys=True))
