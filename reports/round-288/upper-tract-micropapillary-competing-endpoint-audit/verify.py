import json
from decimal import Decimal, ROUND_HALF_UP

D = Decimal

def one_decimal_pct(numerator, denominator):
    return str((100 * D(numerator) / D(denominator)).quantize(D("0.1"), rounding=ROUND_HALF_UP))

def age_bound(mean_low, sd_high, n, sample_sd):
    # If one value is lower by d, the other n-1 deviations sum to d.
    # Cauchy-Schwarz gives sum of squares >= d^2 * n/(n-1).
    total_squares = D(n - 1 if sample_sd else n) * sd_high**2
    return mean_low - (total_squares * D(n - 1) / D(n)).sqrt()

n = 18
mean_print = D("66.28")
sd_print = D("8.30")
half_unit = D("0.005")
sample_bound = age_bound(mean_print - half_unit, sd_print + half_unit, n, True)
population_bound = age_bound(mean_print - half_unit, sd_print + half_unit, n, False)
assert min(sample_bound, population_bound) > 32
assert one_decimal_pct(18, 416) == "4.3"
assert one_decimal_pct(19, 416) == "4.6"
assert one_decimal_pct(24, 901) == "2.7"

output = {
    "md_anderson_author_manuscript": {
        "upper_tract_pool": 416,
        "nonmetastatic_analysis": 18,
        "nonmetastatic_count_over_pool_pct": one_decimal_pct(18, 416),
        "all_identified_micropapillary": 19,
        "all_identified_count_over_pool_pct": one_decimal_pct(19, 416),
        "not_in_nonmetastatic_analysis": 19 - 18,
        "micropapillary_table_5_age_summary": {
            "n": n,
            "mean_years_print": str(mean_print),
            "sd_years_print": str(sd_print),
            "rounding_lower_mean": str(mean_print - half_unit),
            "rounding_upper_sd": str(sd_print + half_unit),
            "minimum_age_lower_bound_sample_sd_years": f"{sample_bound:.6f}",
            "minimum_age_lower_bound_population_sd_years": f"{population_bound:.6f}",
            "both_conservative_bounds_exceed_32": min(sample_bound, population_bound) > 32
        }
    },
    "taiwan_author_abstract_positive_control": {
        "renal_pelvis_and_ureter_pool": 901,
        "micropapillary": 24,
        "one_decimal_pct": one_decimal_pct(24, 901)
    }
}
print(json.dumps(output, ensure_ascii=False, indent=2, sort_keys=True))
