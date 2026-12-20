#!/usr/bin/env python3
"""R185: replay of published group totals; no source download or patient records."""
import json
from fractions import Fraction as F
from math import ceil, log, sqrt
from statistics import NormalDist

def quoted_percent(target, places, max_n):
    p = F(target)
    half = F(1, 2 * (10 ** places))
    return [[k, n] for n in range(1, max_n + 1)
            for k in range(n + 1) if p - half <= F(100 * k, n) < p + half]

def percent(k, n, places=6):
    return round(100 * k / n, places)

def wald_bounds(lo, hi, published_events):
    q = NormalDist().inv_cdf(0.975)
    half_print_unit = 0.005
    se = log(hi / lo) / (2 * q)
    se_high = log((hi + half_print_unit) / (lo - half_print_unit)) / (2 * q)
    events = 4 / (se_high * se_high)
    return {
        "printed_interval": [lo, hi],
        "maximum_events_from_public_group": published_events,
        "center_log_interval_se": round(se, 9),
        "maximum_rounded_se": round(se_high, 9),
        "minimum_se_at_public_event_cap": round(2 / sqrt(published_events), 9),
        "fractional_event_requirement_at_maximum_se": round(events, 9),
        "integer_event_requirement_at_maximum_se": ceil(events),
    }

pct = ["53.8", "32.1", "7.1", "3.8"]
rows = {v: quoted_percent(v, 1, 28) for v in pct}
nsets = {k: {n for _, n in rows[k]} for k in pct}
stage = {
    "cohort": 28,
    "reported_percent_sum": float(sum(map(F, pct))),
    "common_n_for_all_four": sorted(set.intersection(*nsets.values())),
    "matches_as_numerator_denominator": rows,
    "common_n_for_I_and_IV": sorted(nsets["53.8"] & nsets["3.8"]),
    "common_n_for_II_and_III": sorted(nsets["32.1"] & nsets["7.1"]),
    "exophytic_count_17_if_full_28_percent": percent(17, 28),
    "early_subgroup_five_year_percent_both_languages": 80.8,
}
assert stage["common_n_for_all_four"] == []
assert stage["common_n_for_I_and_IV"] == [26]
assert stage["common_n_for_II_and_III"] == [28]
assert not [a for a in quoted_percent("60.6", 1, 28) if a[0] == 17]

os = wald_bounds(0.75, 8.40, 5)
pfs = wald_bounds(0.81, 8.78, 6 + 5)
assert os["integer_event_requirement_at_maximum_se"] == 11
assert pfs["integer_event_requirement_at_maximum_se"] == 11
other_os = {"LVSI": wald_bounds(0.07, 9.09, 5),
            "stromal_depth": wald_bounds(0.37, 48.08, 5)}
assert all(v["integer_event_requirement_at_maximum_se"] <= 5 for v in other_os.values())

n = 13
s12, s24, s60 = F(12, 13), F(11, 13), F(9, 13)
first_risk = 1 / (1 - s12)
second_risk = 1 / (1 - s24 / s12)
later_single_required = 1 / (1 - s60 / s24)
leavers_at_24 = (n + 1) // 2
d_at_24 = 2
max_risk_after_24 = n - leavers_at_24
highest_with_two_later_events = s24 * F(max_risk_after_24 - 2, max_risk_after_24)
assert (first_risk, second_risk) == (13, 12)
assert later_single_required.denominator != 1 and highest_with_two_later_events < s60 < s24
stages_hu = [percent(k, n) for k in [6, 6, 1]]

out = {
    "Peking_Union_2013_stage_denominators": stage,
    "West_China_2024_Cox": {"OS_FIGO": os, "PFS_FIGO": pfs, "other_OS_rows": other_os},
    "West_China_2024_internal_control": {
        "stage_percent_of_49": [percent(k, 49, 1) for k in [37, 6, 6]],
        "category_17_percent_of_49": percent(17, 49),
        "category_18_percent_of_49": percent(18, 49),
    },
    "Zhengzhou_2019_five_year_bounds": {
        "stage_control_percent": stages_hu,
        "quoted_one_two_five_year": [str(v) for v in (s12, s24, s60)],
        "maximum_number_of_observed_five_year_survivors_with_median_around_24": n // 2,
        "conditional_deaths_by_24_for_ordinary_KM": d_at_24,
        "conditional_minimum_censorings_by_24_if_median_at_most_24": leavers_at_24 - d_at_24,
        "risk_set_required_for_exactly_one_later_event": str(later_single_required),
        "two_or_more_later_events_maximal_KM": str(highest_with_two_later_events),
        "two_or_more_later_events_maximal_KM_percent": round(100 * float(highest_with_two_later_events), 6),
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
