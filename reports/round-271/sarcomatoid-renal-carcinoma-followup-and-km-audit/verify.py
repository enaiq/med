from fractions import Fraction
from math import sqrt
import json


def q(x):
    return Fraction(str(x))


def least_q(n, l, h, m):
    remaining_mean = (n*m - l - h)/(n-2)
    assert l <= remaining_mean <= h
    return (l-m)**2+(h-m)**2+(l+h-2*m)**2/(n-2)


n = 9
l, h, m = map(q, ("2", "34", "10.1"))
ll, lu = l - q(".5"), l + q(".5")
hl, hu = h - q(".5"), h + q(".5")
ml, mu = m - q(".05"), m + q(".05")
assert ll + hl > 2*mu
assert (lu - ml) + (lu + hu - 2*ml)/(n-2) < 0
assert hl > mu
Q = least_q(n, lu, hl, mu)
sd = sqrt(Q/(n-1))
se = sd/sqrt(n)
upper_reported_pm = q("2.95")
assert se > upper_reported_pm
print(json.dumps({
    "guangxi_adult_followup": {
        "n": n,
        "adult_age_range_years": [34, 69],
        "range_months_as_printed": [2, 34],
        "mean_plus_minus_as_printed_months": ["10.1", "2.9"],
        "rounded_endpoints_most_favorable_months": [float(lu), float(hl)],
        "rounded_mean_most_favorable_months": float(mu),
        "minimum_sum_of_squared_deviations_months_squared": str(Q),
        "minimum_ordinary_sample_sd_months": round(sd, 8),
        "minimum_ordinary_sample_sem_months": round(se, 8),
        "upper_rounding_boundary_for_printed_plus_minus_2_9": float(upper_reported_pm)
    },
    "shanxi_adult_tab_iii": {
        "adult_cohort_n": 21,
        "adult_age_range_years": [30, 77],
        "cutoff_rows": {
            "under_50_percent": {"n": 7, "printed_median_months": 12, "one_year_percent": 100},
            "at_least_50_percent": {"n": 14, "printed_median_months": 24, "one_year_percent": 64.2}
        },
        "ordinary_right_continuous_km_survival_upper_at_exact_median_percent": 50,
        "rounded_median_12_may_allow_a_true_median_above_12_months": True
    }
}, indent=2))
