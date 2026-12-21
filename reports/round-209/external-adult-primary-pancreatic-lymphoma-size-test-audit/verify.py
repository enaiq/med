#!/usr/bin/env python3
"""Recompute published aggregate fields without patient data or dependencies."""
import json
import math
from fractions import Fraction as F

TOTAL = 29
FIELDS = (
    ("pancreatic_duct_dilation", 5, 366),
    ("common_bile_duct_dilation", 12, 823),
    ("small_foci_of_necrosis", 3, 950),
)
MODEL = ("Pearson", "Yates", "Fisher_two_sided")


def tables(N, group, full_count):
    """Possible retained positive total e and positives a in group >10 cm."""
    for e in range(max(1, full_count-(TOTAL-N)), min(full_count, N-1)+1):
        for a in range(max(0, group+e-N), min(group, e)+1):
            yield e, a


def calc(N, g, e, a):
    """Return df=1 Pearson, ordinary Yates, Fisher probability-ordering tails."""
    d = abs(N*a-g*e)
    divisor = g*(N-g)*e*(N-e)
    pearson = math.erfc(math.sqrt(N*d*d/(2*divisor)))
    yates_doubled = max(0, 2*d-N)
    yates = math.erfc(math.sqrt(N*yates_doubled**2/(8*divisor)))
    threshold = math.comb(e, a)*math.comb(N-e, g-a)
    weights = [
        math.comb(e, v)*math.comb(N-e, g-v)
        for v in range(max(0, e+g-N), min(e, g)+1)
    ]
    fisher = sum(w for w in weights if w <= threshold)/math.comb(N, g)
    return (pearson, yates, fisher)


def published(p, p3):
    return (p3-0.5)/1000 <= p < (p3+0.5)/1000


nearest = {m: {} for m in MODEL}
full = {m: {} for m in MODEL}
min_excluded = {m: {} for m in MODEL}
pairs = {m: {} for m in MODEL}
for name, count, p3 in FIELDS:
    at_full = [[] for m in MODEL]
    matches = [set() for m in MODEL]
    for N in range(2, TOTAL+1):
        for g in range(1, N):
            for e, a in tables(N, g, count):
                for ix, p in enumerate(calc(N, g, e, a)):
                    if N == TOTAL:
                        at_full[ix].append(p)
                    if published(p, p3):
                        matches[ix].add((N, g))
    for i,m in enumerate(MODEL):
        p0 = min(at_full[i], key=lambda p: (abs(p-p3/1000), p))
        nearest[m][name] = round(p0, 12)
        full[m][name] = sorted(g for N,g in matches[i] if N == TOTAL)
        min_excluded[m][name] = (TOTAL-max(N for N,g in matches[i])
                                 if matches[i] else None)
        pairs[m][name] = matches[i]

all_same_model = {m: sorted(set.intersection(*(pairs[m][k] for k,_,_ in FIELDS)))
                  for m in MODEL}
test_unrestricted = sorted(set.intersection(*(set.union(*(pairs[m][k] for m in MODEL))
                                             for k,_,_ in FIELDS)))
assert all(x==[] for x in all_same_model.values())
assert all(full["Pearson"][k]==[] for k,_,_ in FIELDS)
assert full["Yates"]["small_foci_of_necrosis"] == [14, 15]
assert min_excluded["Pearson"]["common_bile_duct_dilation"] == 1
assert published(calc(28, 7, 11, 3)[0], 823)

def whole_pct(k, n):
    return (F(100*k, n)+F(1, 2)).__floor__()

denom_lower_open = F(2300)/F(161, 2)
denom_upper_closed = F(2300)/F(159, 2)
denom_spacing = [d for d in range(23, int(denom_upper_closed)+1)
                 if whole_pct(23, d) == 80]
assert denom_spacing == [] and whole_pct(23, TOTAL) == 79
controls = {k: {"count": v, "nearest_integer_percent": whole_pct(v, TOTAL)}
            for k, v in {"body": 3, "tail": 4, "uncinate": 16,
                         "pancreatic_duct_dilation":5, "common_bile_duct_dilation":12,
                         "small_foci_of_necrosis":3}.items()}
union = [n for n in range(max(23,16), min(TOTAL, 23+16)+1) if whole_pct(n,TOTAL)==90]
assert union==[26]
res = {
    "published_aggregate_size_tests": {
        "pooled_n": TOTAL,
        "published_age_range": [55, 88],
        "feature_rows": [{"feature": k, "positive_pooled_count": n, "published_p": p/1000}
                         for k,n,p in FIELDS],
        "nearest_p_if_all_29_in_binary_test": nearest,
        "matching_over_10_cm_counts_at_full_n": full,
        "min_rows_omitted_if_endpoints_considered_separately": min_excluded,
        "matching_common_n_and_over_10_cm_count_by_method": all_same_model,
        "matching_common_n_and_over_10_cm_count_if_methods_may_vary": test_unrestricted,
        "single_endpoint_positive_control_only": {"feature": "common_bile_duct_dilation",
            "retained_n": 28, "size_group_members": 7, "retained_positive_total": 11,
            "positives_in_size_group": 3, "Pearson_p": round(calc(28,7,11,3)[0],12)},
    },
    "anatomic_site_table_and_rounding": {
        "printed_head_count": 23, "printed_head_integer_percent": 80,
        "head_exact_percent_at_29": round(2300/TOTAL,9),
        "head_nearest_integer_percent_at_29": whole_pct(23,TOTAL),
        "denominator_lower_open": float(denom_lower_open),
        "denominator_upper_closed": float(denom_upper_closed),
        "matching_head_denominators": denom_spacing,
        "neighbor_integer_rounding_controls": controls,
        "feasible_head_or_uncinate_counts_from_reported_90_percent": union,
        "head_uncinate_overlap_if_90_percent_is_rounded_union": 23+16-union[0],
    },
}
print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))
