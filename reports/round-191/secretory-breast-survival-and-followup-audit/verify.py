#!/usr/bin/env python3
"""Round 191: exact arithmetic on publisher-level aggregate fields."""
import json
from fractions import Fraction as F


def band_percent(text):
    p = F(text) / 100
    half_last_printed_unit = F(1, 20000)
    return p - half_last_printed_unit, p + half_last_printed_unit


def floor(x):
    return x.numerator // x.denominator


def crude_complements(n, printed):
    lo, hi = band_percent(printed)
    return [
        {"survivors": k, "complement": n - k, "percent": float(100 * F(k, n))}
        for k in range(n + 1)
        if lo <= F(k, n) < hi
    ]


def main():
    n = 190
    s10 = band_percent("81.58")
    s20 = band_percent("76.84")
    b10 = band_percent("93.16")
    b20 = band_percent("93.16")
    # Ordinary record-duration median at 97 months implies at most half
    # the original cohort can remain at risk after this time.
    late_risk_cap = n // 2
    late_ratio_lower = s20[0] / s10[1]
    late_ratio_upper = s20[1] / s10[0]
    d_10_max = floor(n * (1 - s10[0]))
    d_late_max = floor(late_risk_cap * (1 - late_ratio_lower))
    one_event_count = sum(
        late_ratio_lower <= F(r - 1, r) <= late_ratio_upper
        for r in range(1, late_risk_cap + 1)
    )
    late_synthetic_group_ratio = F(81, 86)
    assert late_ratio_lower <= late_synthetic_group_ratio <= late_ratio_upper
    assert one_event_count == 0
    assert d_10_max + d_late_max == 40
    css_late_drop_max = b10[1] - b20[0]
    css_one_drop_min = b10[0] / late_risk_cap
    assert css_late_drop_max < css_one_drop_min
    vals = dict(
        OS_5="89.47",
        OS_10="81.58",
        OS_20="76.84",
        BCSS_5="95.79",
        BCSS_10_and_20="93.16",
    )
    combos = {k: crude_complements(n, v) for k, v in vals.items()}
    assert all(len(xs) == 1 for xs in combos.values())
    report = {
        "gong_same_ordinary_clock": {
            "cohort_n": n,
            "duration_median_months": 97,
            "late_risk_upper_count": late_risk_cap,
            "OS_late_ratio_interval": [float(late_ratio_lower), float(late_ratio_upper)],
            "OS_10y_death_count_upper": d_10_max,
            "OS_10_to_20y_death_count_lower": 2,
            "OS_10_to_20y_death_count_upper": d_late_max,
            "OS_20y_death_count_upper": d_10_max + d_late_max,
            "one_late_event_compatible_risk_sizes": one_event_count,
            "synthetic_positive_control_survival_ratio": float(late_synthetic_group_ratio),
            "BCSS_10_to_20y_maximum_printing_difference_pp": float(100 * css_late_drop_max),
            "BCSS_one_late_event_minimum_drop_pp": float(100 * css_one_drop_min),
            "five_printed_rates_as_crude_n190_fractions": combos,
            "minimum_difference_from_OS_20y_crude_count": (
                combos["OS_20"][0]["complement"] - (d_10_max + d_late_max)
            ),
        },
        "published_followup_scope_and_range": {
            "fudan_earlier_cohort_n": 15,
            "fudan_earlier_observed_followup_n": 13,
            "fudan_earlier_missing_followup_n": 2,
            "fudan_earlier_max_followup_months": 55,
            "fudan_earlier_shortfall_to_60_month_endpoint": 60 - 55,
            "chinese_medical_journal_cohort_n": 5,
            "chinese_medical_journal_observed_followup_n": 4,
        },
    }
    print(json.dumps(report, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
