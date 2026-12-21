"""Check the reported aggregate stage and gender means in MP05-05."""
import json
from fractions import Fraction as F

stage_n = [3, 4, 7, 7]
stage_m = [F("11.3"), F("17.3"), F("30.4"), F("11.6")]
sex_n = [15, 6]
sex_m = [F("18.3"), F("22.3")]
n = sum(stage_n)
overall = F("19.4")
eps = F("0.05")
assert n == sum(sex_n) == 31 - 10


def weighted(counts, values):
    return sum(k * v for k, v in zip(counts, values)) / sum(counts)


def bounds(x):
    return [x - eps, x + eps]


by_stage, by_sex = weighted(stage_n, stage_m), weighted(sex_n, sex_m)
gap = bounds(overall)[0] - bounds(by_stage)[1]
assert by_stage == F(3971, 210) and gap == F(41, 105)
assert bounds(overall)[0] <= by_sex < bounds(overall)[1]

print(json.dumps({
    "taipei_printed_screened_excluded_included": [31, 10, n],
    "taipei_printed_overall_mean_months": float(overall),
    "taipei_printed_stage_counts_1_to_4": stage_n,
    "taipei_printed_stage_means_months_1_to_4": list(map(float, stage_m)),
    "stage_weighted_mean_months": float(by_stage),
    "stage_weighted_rounding_bounds_months": list(map(float, bounds(by_stage))),
    "overall_printed_rounding_bounds_months": list(map(float, bounds(overall))),
    "minimum_gap_months_allowing_rounding": float(gap),
    "gender_count_and_mean_order_male_female": [sex_n, list(map(float, sex_m))],
    "gender_weighted_mean_months": float(by_sex),
    "qingdao_adult_scope_control": {"n": 16, "range_years": [40, 85], "male": 15, "female": 1},
}, indent=2))
