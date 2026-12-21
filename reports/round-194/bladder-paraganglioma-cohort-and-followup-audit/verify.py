#!/usr/bin/env python3
"""Round 194: exact and numerical checks of published aggregate statistics."""
import datetime
import json
import math
from fractions import Fraction as F


def calendar_add_months(start, count):
    q, r = divmod(start.year * 12 + start.month - 1 + count, 12)
    return datetime.date(q, r + 1, start.day)


def finished_months(start, end):
    m = (end.year - start.year) * 12 + end.month - start.month
    return m - int(end.day < start.day)


def unsigned_t_two_sided(t, df, grids=4096):
    def integral(a):
        h = a / grids
        mid = sum(math.sin((2 * j - 1) * h)**(df - 1) for j in range(1, grids // 2 + 1))
        even = sum(math.sin(2 * j * h)**(df - 1) for j in range(1, grids // 2))
        return h * (math.sin(a)**(df - 1) + 4 * mid + 2 * even) / 3

    return integral(math.atan2(math.sqrt(df), abs(t))) / integral(math.pi / 2)


def pool(n1, m1, sd1, n2, m2, sd2):
    n = n1 + n2
    mean = (n1 * m1 + n2 * m2) / n
    within = (n1 - 1) * sd1**2 + (n2 - 1) * sd2**2
    between = n1 * (m1 - mean)**2 + n2 * (m2 - mean)**2
    sd = math.sqrt((within + between) / (n - 1))
    t = (m2 - m1) / math.sqrt(within / (n - 2) * (1 / n1 + 1 / n2))
    return {
        "pooled_mean": mean, "pooled_sample_SD": sd,
        "equal_variance_t": t, "equal_variance_df": n - 2,
        "equal_variance_two_sided_p": unsigned_t_two_sided(t, n - 2),
    }


def one_decimal_candidates(text, max_denominator):
    mid, h = F(text), F(1, 20)
    return [[x, n] for n in range(1, max_denominator + 1) for x in range(n + 1)
            if mid - h <= F(100 * x, n) < mid + h]


def main():
    start = datetime.date(2010, 1, 1)
    pub = datetime.date(2026, 12, 5)
    earlier_net = datetime.date(2026, 11, 23)
    y_upper = datetime.date(2027, 1, 1)
    beyond = calendar_add_months(start, 218)
    assert beyond > pub and finished_months(start, y_upper) == 204
    assert not one_decimal_candidates("44.9", 29)
    g1 = pool(7, 40.0, 20.1, 10, 62.9, 10.8)
    g2 = pool(10, 43.6, 17.5, 7, 67.6, 9.3)
    p2 = [g1["equal_variance_two_sided_p"], g2["equal_variance_two_sided_p"]]
    assert [round(x, 3) for x in p2] == [0.008, 0.005]
    assert [round(g["pooled_mean"], 1) for g in [g1, g2]] == [53.5, 53.5]
    assert [round(g["pooled_sample_SD"], 1) for g in [g1, g2]] == [18.8, 18.8]

    d = {
        "pumch_dates": {
            "earliest_allowed_month_for_recorded_admission_or_diagnosis": str(start),
            "paper_issue_date": str(pub), "other_public_date": str(earlier_net),
            "max_complete_months_by_issue_date": finished_months(start, pub),
            "max_complete_months_by_other_public_date": finished_months(start, earlier_net),
            "generous_upper_months_through_end_of_2026": finished_months(start, y_upper),
            "printed_longest_months": 218,
            "earliest_date_plus_printed_218_months": str(beyond),
            "days_from_issue_to_earliest_218_month_date": (beyond - pub).days,
            "minimum_gross_gap_months_even_if_218_rounded": float(F("217.5") - 204),
        },
        "pumch_same_hospital_roles": {
            "earlier_groups_according_to_function_label": [11, 18],
            "later_groups_according_to_function_label": [41, 2],
            "max_F_if_earlier_is_wholly_nested_and_labels_unchanged": 11 + (43 - 29),
            "max_aggregate_overlap_with_unchanged_binary_labels": min(11, 41) + min(18, 2),
            "min_earlier_nonfunctional_records_excluded_or_recoded_if_same_framework": 18 - 2,
            "headache_rate_feasible_counts_up_to_29": one_decimal_candidates("44.9", 29),
            "neighbor_rate_controls_out_of_29": [1800 / 29, 600 / 29, 1200 / 29, 200 / 29],
        },
        "zhongshan_age_bins_as_mean_and_sample_SD": {
            "by_diagnosis_timing": g1,
            "by_group_A_or_B": g2,
        },
    }
    print(json.dumps(d, sort_keys=True, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
