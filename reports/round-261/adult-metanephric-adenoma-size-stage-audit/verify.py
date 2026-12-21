"""Offline diameter bounds from the publication and a clinical TNM reference."""
from decimal import Decimal as D
from fractions import Fraction as F
import json

N_A, N_B = 13, 1
N = N_A + N_B
A, B = F(4), F(7)
sum_top = N_A * A + N_B * B
mean_ceiling = sum_top / N
printed_mean_low = F("5.15")
printed_range_max_low = F("8.95")
assert mean_ceiling < printed_mean_low
assert B < printed_range_max_low

def out(frac):
    return format(D(frac.numerator) / D(frac.denominator), ".8f")

pooled_mean = (4 * F("2.5") + 14 * F("5.2")) / 18
rounded_half_step = F("0.05")
whole = F("3.9")
assert pooled_mean - rounded_half_step > whole + rounded_half_step

print(json.dumps({
    "study_entire_adult_group": {
        "enrolled": 18, "age_range_years": [18, 66],
        "classic_ma": 10, "named_malignant_ma": 2, "named_composite_ma": 6
    },
    "same_diameter_aggregation_condition": {
        "printed_entire_group_mean_cm": "3.9",
        "printed_other_subgroup_n": 4,
        "printed_other_subgroup_mean_cm": "2.5",
        "weighted_mean_cm": out(pooled_mean),
        "relaxed_weighted_mean_rounding_limits_cm": [out(pooled_mean - rounded_half_step), out(pooled_mean + rounded_half_step)],
        "relaxed_abstract_mean_rounding_limits_cm": [out(whole - rounded_half_step), out(whole + rounded_half_step)]
    },
    "study_clinical_t1_subgroup": {
        "t1a": N_A, "t1b": N_B, "total": N,
        "printed_preoperative_mean_cm": "5.2",
        "printed_preoperative_range_cm": ["3.5", "9.0"]
    },
    "same_maximum_diameter_ordinary_clinical_tnm_condition": {
        "t1a_inclusive_ceiling_cm": str(A),
        "t1b_inclusive_ceiling_cm": str(B),
        "subgroup_total_diameter_ceiling_cm": str(sum_top),
        "subgroup_mean_diameter_ceiling_exact_cm": str(mean_ceiling),
        "subgroup_mean_diameter_ceiling_cm": out(mean_ceiling),
        "one_decimal_published_mean_relaxed_lower_edge_cm": out(printed_mean_low),
        "one_decimal_published_maximum_relaxed_lower_edge_cm": out(printed_range_max_low),
        "minimum_mean_gap_cm": out(printed_mean_low - mean_ceiling),
        "minimum_maximum_gap_cm": out(printed_range_max_low - B)
    }
}, ensure_ascii=False, indent=2))
