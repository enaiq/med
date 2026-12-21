#!/usr/bin/env python3
"""Replay the published aggregate fields; no individual records."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
D=Decimal

def candidates(percent,n):
    return [k for k in range(n+1) if (100*D(k)/D(n)).quantize(D(1),rounding=ROUND_HALF_UP)==D(percent)]

n=34
abstract=[46,39,32]
results=[50,32,24]
a=[candidates(x,n) for x in abstract]
b=[candidates(x,n) for x in results]
assert a==[[],[],[11]]
assert b==[[17],[11],[8]]

sizes=[12,55]
means=list(map(Fraction,["42.8","40.3"]))
half=Fraction("0.05")
combined=sum(z*m for z,m in zip(sizes,means))/sum(sizes)
equal_weight=sum(means)/2
overall=Fraction("41.6")
gap=(overall-half)-(combined+half)
assert gap>0 and sum(sizes)==67
assert (4+30,8+25)==(34,33)

def sd(x):
    return str((D(x.numerator)/D(x.denominator)).quantize(D("0.0001"),rounding=ROUND_HALF_UP))

out={
    "wenzhou_adults": {
        "n": n,
        "age_range_years": [20,78],
        "symptom_order": ["abdominal_mass","hypertension","abdominal_pain"],
        "abstract_print_pct": abstract,
        "results_print_pct": results,
        "integer_matches_abstract": a,
        "integer_matches_results": b,
    },
    "pumch_historical_paper_only": {
        "n": sum(sizes),
        "age_range_years": [15,61],
        "pooled_count_men": 4+30,
        "pooled_count_women": 8+25,
        "weighted_mean_years": sd(combined),
        "weighted_rounding_interval_years_approx": [sd(combined-half),sd(combined+half)],
        "printed_overall_rounding_interval_years": [sd(overall-half),sd(overall+half)],
        "separation_years_approx": sd(gap),
        "equal_weight_across_two_printed_means_years": sd(equal_weight),
    },
}
print(json.dumps(out,indent=2,sort_keys=True))
