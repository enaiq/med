#!/usr/bin/env python3
"""R186: exact replays of reported cohort totals and follow-up-clock bounds."""
import json
from datetime import date
from fractions import Fraction as F

def num(v, places=9):
    return round(float(v), places)

def as_percent(k, n, places=6):
    return num(F(100 * k, n), places)

# Both abstracts in the same Chinese journal record.
cn = [F("75.7"), F(25), F(165)]
en = [F("63.7"), F(13), F(153)]
delta = [c - e for c, e in zip(cn, en)]
earliest = date(2006, 7, 1)
latest = date(2019, 7, 31)
days = (latest - earliest).days
month_days = F("365.2425") / 12
calendar_cap = days / month_days
printed_cn_max_lower = F("164.5")
totals_if_integer_months = [
    [s for s in range(1000) if u - F("0.05") <= F(s, 6) < u + F("0.05")]
    for u in (cn[0], en[0])
]
assert delta == [12, 12, 12] and calendar_cap < printed_cn_max_lower
assert totals_if_integer_months == [[454], [382]]

# Saliba & Evrard. Same-clock, nested-group check; no patient records.
n = 94
r_total, r_detail = 12, 11
wide_min_upper, detail_min_lower = F("13.5"), F("15.5")
wide_max_lower, detail_max_upper = F("42.5") * 12, F("396.5")
large_mean_lower = F("8.5") * 12
large_max_upper = F("43.5") * 12
small_mean_upper = F("52.5")
required_outside = int(wide_min_upper < detail_min_lower) + int(wide_max_lower > detail_max_upper)
shared_clock_mean_ceiling = (r_detail * small_mean_upper + large_max_upper) / r_total
summed_clock_gap_floor = r_total * large_mean_lower - large_max_upper - r_detail * small_mean_upper
printed_rate = F("12.7")
half_decimal_point = F("0.05")
rounding_denom_open_low = F(100 * r_total) / (printed_rate + half_decimal_point)
rounding_denom_closed_high = F(100 * r_total) / (printed_rate - half_decimal_point)
possible_denoms = [k for k in range(1, n + 1) if rounding_denom_open_low < k <= rounding_denom_closed_high]
assert required_outside == 2 and required_outside > r_total - r_detail
assert shared_clock_mean_ceiling < large_mean_lower and summed_clock_gap_floor == F("124.5")
assert possible_denoms == []
assert (1000 * r_total // n) / 10 == 12.7

# Original Fudan group and the linked review's one summary row.
statuses = {"without_reported_recurrence": 7, "stable_residual": 2, "lost_to_followup": 1}
assert sum(statuses.values()) == 10
fu_fudan = [6, 84]
fu_review = [7, 84]

results = {
    "Xie2020_bilingual_followup": {
        "summary_order": ["mean", "minimum", "maximum"],
        "Chinese_months": list(map(num, cn)),
        "English_months": list(map(num, en)),
        "Chinese_minus_English_months": list(map(num, delta)),
        "max_possible_calendar_days_from_admission_or_later": days,
        "max_possible_calendar_months_from_admission_or_later": num(calendar_cap),
        "gap_from_rounded_Chinese_max_lower_edge_months": num(printed_cn_max_lower - calendar_cap),
        "possible_sum_if_six_whole_month_observations": totals_if_integer_months,
    },
    "Saliba2009_recurrence_bounds": {
        "cohort": n,
        "local_recurrence_group_n": r_total,
        "initial_surgery_duration_reported_group_n": r_detail,
        "count_required_outside_smaller_range_if_same_clock": required_outside,
        "distinct_group_size_drop": r_total - r_detail,
        "minimum_mean_months_implied_by_9_rounded_years": num(large_mean_lower),
        "maximum_mean_months_if_same_clock_and_nested": num(shared_clock_mean_ceiling),
        "minimum_total_clock_offset_if_nested_same_first_recurrence_person_month": num(summed_clock_gap_floor),
        "minimum_average_clock_offset_if_nested_same_first_recurrence_months": num(summed_clock_gap_floor / r_detail),
        "crude_percent_with_94": as_percent(12, 94),
        "crude_percent_with_73_if_known_status_forms_partition": as_percent(12, 73),
        "possible_integer_denominator_for_12_as_12_7_nearest_tenth": possible_denoms,
        "continuous_denominator_for_12_as_12_7_nearest_tenth": [num(rounding_denom_open_low), num(rounding_denom_closed_high)],
    },
    "You2024_to_Frontiers2026": {
        "Fudan_cohort": 10, "Fudan_statuses": statuses,
        "Fudan_prose_followup_range_months": fu_fudan,
        "literature_review_row_followup_range_months": fu_review,
        "review_minus_Fudan_months": [r - s for r, s in zip(fu_review, fu_fudan)],
    },
    "Engel2021_reference_control": {"review_cohort": 198, "metastases_group": 13,
                                     "crude_metastases_percent": as_percent(13, 198)},
}

print(json.dumps(results,ensure_ascii=False,indent=2,sort_keys=True))
