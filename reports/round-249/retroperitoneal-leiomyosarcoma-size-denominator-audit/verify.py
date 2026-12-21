#!/usr/bin/env python3
"""Reproduce the 118-person paper's printed thresholds using aggregate integers."""
import json
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN, getcontext

getcontext().prec = 48
N = 118
D = Decimal
tenth = D(".1")

def pct(k, n=N):
    return D(100*k) / D(n)

def fmt(x, mode=ROUND_HALF_UP):
    return str(x.quantize(tenth, rounding=mode))

def candidates(label):
    return [k for k in range(N + 1) if fmt(pct(k)) == label]

def check(k, label):
    x = pct(k)
    return {"count": k, "print": label, "exact_pct_8dp": str(x.quantize(D(".00000001"))),
            "nearest_1dp_pct": fmt(x), "trunc_1dp_pct": fmt(x, ROUND_DOWN),
            "compatible_counts_at_118_nearest_1dp": candidates(label)}

gt5 = check(85, "73.7")
le5 = check(31, "26.3")
lower, upper = D("73.65"), D("73.75")
d_open, d_closed = D(8500)/upper, D(8500)/lower
ds = [d for d in range(int(d_open)+1, int(d_closed)+1) if fmt(pct(85,d)) == "73.7"]
assert gt5["compatible_counts_at_118_nearest_1dp"] == [87]
assert le5["compatible_counts_at_118_nearest_1dp"] == [31]
assert not ds
stages = [check(k,s) for k,s in zip((35,16,55,12), ("29.6","13.5","46.6","10.1"))]
assert all(r["print"] == r["trunc_1dp_pct"] for r in stages)
o = {"table_1_header_n": N, "threshold_gt5_cm": gt5, "threshold_le5_cm": le5,
     "threshold_printed_counts_sum": 85+31,
     "threshold_count_sums_short_of_header": N-(85+31),
     "fixed_85_compatible_integer_denominators": ds,
     "fixed_85_nearest_1dp_denominator_interval_lower_open_upper_closed_8dp":
         [str(x.quantize(D(".00000001"))) for x in (d_open,d_closed)],
     "complete_case_116_gt5_nearest_1dp_pct": fmt(pct(85,116)),
     "stage_total": sum(x["count"] for x in stages), "stage_truncation_control": stages,
     "published_age_bands": {"lt60":76, "ge60":42},
     "published_presentation_history_bands": {"initial":47, "second":41, "later":30},
     "adjacent_denominator_control": [check(99, "83.9"),check(28, "23.7")]}
print(json.dumps(o,ensure_ascii=False,sort_keys=True,indent=2))
