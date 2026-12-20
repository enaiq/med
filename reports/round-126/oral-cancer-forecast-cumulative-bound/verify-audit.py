#!/usr/bin/env python3
"""Standalone check from the published aggregate table and two fitted curves."""
from fractions import Fraction as F
import json
from math import ceil, exp, log
from pathlib import Path

here = Path(__file__).resolve().parent
d = json.loads((here / "aggregate-inputs.json").read_text(encoding="utf-8"))
rows = d["table2"]
base = d["axis_base"]
K = d["logistic"]["ceiling"]
C, k = (F(d["logistic"][name]) for name in ("C", "k"))
P = tuple(map(F, d["polynomial_c_b_a"]))


def display(s):
    v = F(s)
    half = F(1, 2 * 10**len(s.split(".")[-1]))
    return v - half, v + half


def logistic(year, C0, k0):
    return K / (1 + float(C0) * exp(-float(k0)*(year-base)))


def poly(year, coefficients):
    return sum(v*(year-base)**power for power, v in enumerate(coefficients))


def fit_quadratic(values):
    matrix = [[F(sum(j**(a+b) for j in range(len(values)))) for b in range(3)]
              + [F(sum(j**a*v for j, v in enumerate(values)))] for a in range(3)]
    for i in range(3):
        pivot = matrix[i][i]
        matrix[i] = [x/pivot for x in matrix[i]]
        for j in range(3):
            if j != i:
                factor = matrix[j][i]
                matrix[j] = [x-factor*y for x,y in zip(matrix[j], matrix[i])]
    return [row[-1] for row in matrix]


Clo, Chi = display(d["logistic"]["C"])
klo, khi = display(d["logistic"]["k"])
coefs_lo, coefs_hi = (tuple(x[j] for x in map(display, d["polynomial_c_b_a"])) for j in (0,1))
ols = fit_quadratic(d["trendline_input_2006_2016"])
assert all(lo <= x <= hi for x,lo,hi in zip(ols,coefs_lo,coefs_hi))

k_intersection_min, k_intersection_max = float(klo), float(khi)
for year, row in rows.items():
    n = row["components_logistic_trendline_forecast"][0]
    lo, hi = [log(float(C)/(K/x-1))/(int(year)-base) for x in (n-.5,n+.5)]
    k_intersection_min = max(lo,k_intersection_min)
    k_intersection_max = min(hi,k_intersection_max)
assert k_intersection_max > k_intersection_min
witness = (k_intersection_min+k_intersection_max)/2

checks = []
for y,row in rows.items():
    y = int(y)
    l, p, _ = row["components_logistic_trendline_forecast"]
    checks.append({
        "year": y,
        "printed_logistic": l,
        "from_printed_parameters_rounded": round(logistic(y,C,k)),
        "from_one_compatible_logistic_parameter_rounded": round(logistic(y,C,witness)),
        "printed_trendline": p,
        "from_printed_polynomial_rounded": round(poly(y,P)),
        "from_independently_fitted_polynomial_without_rounding_coefficients": round(poly(y,ols))
    })
assert sum(x["printed_logistic"] == x["from_printed_parameters_rounded"] for x in checks) == 5
assert all(x["printed_logistic"] == x["from_one_compatible_logistic_parameter_rounded"] and
           x["printed_trendline"] == x["from_printed_polynomial_rounded"] and
           x["printed_trendline"] == x["from_independently_fitted_polynomial_without_rounding_coefficients"]
           for x in checks)

def bound(first,last,reported,known_third_floor):
    years = range(first,last+1)
    center = sum((logistic(y,C,k)+float(poly(y,P)))/3 for y in years)
    lower_two = sum((logistic(y,Chi,klo)+float(poly(y,coefs_lo)))/3 for y in years)
    # Allow 0.5 error from rounding each of the three model cells (averaging
    # adds <= 0.5), plus 0.5 from final rounding of the annual total.
    rounding_allowance = len(years)
    lower = lower_two + float(known_third_floor)/3 - rounding_allowance
    max_implied_third_sum = 3*(reported + rounding_allowance - lower_two)
    return {
        "window_inclusive": [first,last],
        "printed_cumulative_increment_after_any_stated_annual_exclusion": reported,
        "two_models_over_three_point": round(center,6),
        "two_models_over_three_lower_parameter_rounding": round(lower_two,6),
        "third_model_sum_lower_bound": float(known_third_floor),
        "rounding_allowance_for_total_annual_city_counts": rounding_allowance,
        "lower_bound_annual_sums_under_conditions": round(lower,6),
        "integer_lower_bound": ceil(lower),
        "shortfall_lower_bound_if_positive": round(max(lower-reported,0),6),
        "maximum_implied_third_model_sum_under_conditions": round(max_implied_third_sum,6)
    }

m1=rows["2025"]["cumulative_changsha"]-rows["2020"]["cumulative_changsha"]
m2=rows["2030"]["cumulative_changsha"]-rows["2025"]["cumulative_changsha"]
n2030=rows["2030"]["annual_changsha"]
n2030_equal=round(F(sum(rows["2030"]["components_logistic_trendline_forecast"]),3))
third2025=rows["2025"]["components_logistic_trendline_forecast"][2]
w1=bound(2021,2025,m1,F(third2025)-F(1,2))
w2=bound(2026,2029,m2-n2030,F(0))
w3=bound(2026,2029,m2-n2030_equal,F(0))
assert w1["integer_lower_bound"] > m1
assert w2["maximum_implied_third_model_sum_under_conditions"] < 0
assert w3["shortfall_lower_bound_if_positive"] == 0

result = {
    "logistic_k_consistent_with_all_six_table_cells_for_printed_C_fixed": [
        round(k_intersection_min,13),round(k_intersection_max,13)],
    "witness_logistic_k_compatible_with_printed_k_rounding": round(witness,13),
    "independent_trendline_by_exact_least_squares_from_table1_c_b_a": list(map(str,ols)),
    "positive_controls": checks,
    "2021_to_2025": w1,
    "2026_to_2029_using_2030_printed_annual_and_published_cumulative": w2,
    "2026_to_2029_using_2030_recomputed_annual_and_published_cumulative": w3
}
print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
