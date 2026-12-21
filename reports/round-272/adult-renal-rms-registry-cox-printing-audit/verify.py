from math import erf, erfc, exp, log, sqrt
from statistics import NormalDist
import json

normal = NormalDist()
z95 = normal.inv_cdf(0.975)
h_upper = 1.35
ci_top_lower = 2.645
printed_p = 0.380
p_print_upper = 0.3805

z_upper = z95 * log(h_upper) / log(ci_top_lower / h_upper)
p_lower = erfc(z_upper / sqrt(2))
z_needed_min = normal.inv_cdf(1 - p_print_upper / 2)
h_needed_min = exp(log(ci_top_lower) * z_needed_min / (z95 + z_needed_min))
assert p_lower > p_print_upper
assert h_needed_min > h_upper

u = 2.65
p_z = normal.inv_cdf(1 - printed_p / 2)
control_h = exp(log(u) * p_z / (z95 + p_z))
control_l = control_h**2 / u
assert f"{control_h:.2f}" == "1.35"
assert f"{control_l:.2f}" == "0.69"
assert f"{u:.2f}" == "2.65"
assert 14 + 35 + 21 == 70

print(json.dumps({
    "adult_rms_registry": {
        "kidney_n": 14,
        "kidney_age_range_years": [28, 68],
        "bladder_n": 35,
        "prostate_n": 21,
        "combined_model_n_as_printed": 70
    },
    "kidney_vs_bladder_univariate": {
        "prose_hr": "1.3",
        "table_hr": "1.35",
        "common_ci": ["0.69", "2.65"],
        "common_printed_p": "0.380",
        "ordinary_log_wald_upper_bound_on_test_z_using_prose_precision": round(z_upper, 8),
        "corresponding_lower_bound_on_ordinary_two_sided_p": round(p_lower, 8),
        "printed_p_rounding_upper": p_print_upper,
        "hr_needed_at_least_to_match_p_and_rounded_ci_top": round(h_needed_min, 8),
        "table_compatible_wald_example_summary_not_patient_data": {
            "hr": round(control_h, 8), "ci_lower": round(control_l, 8),
            "ci_upper": u, "two_sided_p": printed_p
        }
    },
    "prostate_vs_bladder_univariate_p_printings": {
        "prose_p": "0.70", "table_p": "0.268",
        "repeated_hr": "0.68", "repeated_ci": ["0.35", "1.34"]
    },
    "chinese_adult_mixed_renal_sarcoma_control": {
        "parent_n": 17,
        "printed_rhabdomyosarcoma_category_n": 2,
        "separately_printed_embryonal_category_n": 1
    }
}, indent=2))
