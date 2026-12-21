#!/usr/bin/env python3
"""Replay only the printed aggregate sex row and independent adult control."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, sqrt

D = Decimal
ONE_PLACE = D("0.1")

def rate(k, n):
    return (100 * D(k) / D(n)).quantize(ONE_PLACE, rounding=ROUND_HALF_UP)

def compatible(n, percent):
    target = D(percent)
    return [k for k in range(n + 1) if rate(k, n) == target]

def exact_count_interval(n, pct):
    p = D(pct)
    return [str(D(n) * x / 100) for x in (p - D("0.05"), p + D("0.05"))]

n_a, n_b = 44, 19
m_a, m_b = 20, 8
n, m = n_a + n_b, m_a + m_b
f_a, f_b = n_a - m_a, n_b - m_b
m_print, f_print = "46.4", "53.6"
x2 = n * (m_a * f_b - m_b * f_a) ** 2 / (n_a * n_b * m * (n-m))
p = erfc(sqrt(x2 / 2))
adult_pathology = [13, 2, 10, 3, 3, 2, 1, 5]

assert (n, m) == (63, 28)
assert not compatible(n, m_print) and not compatible(n, f_print)
assert (rate(m_a, n_a), rate(m_b, n_b), rate(m, n)) == tuple(map(D, ("45.5", "42.1", "44.4")))
assert round(p, 3) == 0.806
assert sum(adult_pathology) == 39

out = {
    "yang_paper_pooled_counts": {
        "males_sum": m,
        "females_complement_if_binary_complete": n-m,
        "group_size_sum": n,
        "males_percent_rounded_1dp": str(rate(m,n)),
        "females_complement_percent_rounded_1dp": str(rate(n-m,n)),
        "group_a_males_percent_rounded_1dp": str(rate(m_a,n_a)),
        "group_b_males_percent_rounded_1dp": str(rate(m_b,n_b)),
        "numerator_range_for_text_males_rounding": exact_count_interval(n,m_print),
        "numerator_range_for_text_females_rounding": exact_count_interval(n,f_print),
        "integer_numerators_for_text_male_pct": compatible(n,m_print),
        "integer_numerators_for_text_female_pct": compatible(n,f_print),
        "pearson_x2_df1": round(x2,10),
        "pearson_p_df1": round(p,10),
    },
    "beijing_adult_reference": {
        "age_range_years": [25,75],
        "published_total": 39,
        "sum_pathology_categories": sum(adult_pathology),
        "neurogenic_category_n": adult_pathology[2],
    }
}
print(json.dumps(out, indent=2, sort_keys=True))
