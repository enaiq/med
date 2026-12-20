"""Offline recheck of published malignant peripheral nerve sheath tumour aggregates."""
import json
from calendar import monthrange
from datetime import date
from fractions import Fraction as F
from math import comb, erfc, exp, sqrt

Z95 = 1.959963984540054


def add_months(d, n):
    y, zero_m = divmod(12 * d.year + d.month - 1 + n, 12)
    m = zero_m + 1
    return date(y, m, min(d.day, monthrange(y, m)[1]))


def whole_months(start, stop):
    n = 12 * (stop.year - start.year) + stop.month - start.month
    return n if add_months(start, n) <= stop else n - 1


def as_percent(x):
    return round(float(100 * x), 9)


def fisher_exact(a, b, c, d):
    first, second = a + b, c + d
    positive, negative = a + c, b + d
    total = first + second
    seen = comb(positive, a) * comb(negative, first - a)
    weights = (comb(positive, i) * comb(negative, first - i)
               for i in range(max(0, first - negative), min(first, positive) + 1))
    return sum(w for w in weights if w <= seen) / comb(total, first)


def crude_two_arm(a, b, c, d):
    left, right = F(a, a + b), F(c, c + d)
    return {
        "first_percentage": as_percent(left),
        "second_percentage": as_percent(right),
        "percentage_point_difference": as_percent(left - right),
        "risk_ratio": round(float(left / right), 9),
        "odds_ratio": round(float(F(a*d, b*c)), 9),
        "two_sided_exact_p": round(fisher_exact(a, b, c, d), 12),
    }


def main():
    tongji_beg = date(2007, 5, 1)
    tongji_pub_max = date(2019, 10, 31)
    tongji_span = whole_months(tongji_beg, tongji_pub_max)
    tongji_residual = (tongji_pub_max - add_months(tongji_beg, tongji_span)).days
    needed_date = add_months(tongji_beg, 160)

    beta, se = 2.497, .938
    rounding = .0005
    rr = [round(exp(beta - Z95 * se), 9), round(exp(beta + Z95 * se), 9)]
    expanded_wald = {
        "ci_lower_range": [round(exp(beta - rounding - Z95 * (se + rounding)), 9),
                           round(exp(beta + rounding - Z95 * (se - rounding)), 9)],
        "ci_upper_range": [round(exp(beta - rounding + Z95 * (se - rounding)), 9),
                           round(exp(beta + rounding + Z95 * (se + rounding)), 9)],
        "p_range": [round(erfc((beta + rounding) / ((se - rounding) * sqrt(2))), 9),
                    round(erfc((beta - rounding) / ((se + rounding) * sqrt(2))), 9)],
    }
    both_available = [max(0, 81 + 55 - 96), min(81, 55)]

    # BJS Open Table 6: aggregate recurrence and non-recurrence counts,
    # surgery plus radiation compared with the surgery-only row.
    bjs_actual = crude_two_arm(4, 8, 32, 23)
    bjs_text_as_numerator = crude_two_arm(8, 4, 32, 23)

    out = {
        "tongji_calendar_same_origin_condition": {
            "first_permissible_day_in_diagnosis_window": tongji_beg.isoformat(),
            "conservative_publication_month_end": tongji_pub_max.isoformat(),
            "max_whole_months_to_publication_month_end": tongji_span,
            "remaining_days_after_whole_months": tongji_residual,
            "printed_longest_months": 160,
            "earliest_date_for_160_complete_months": needed_date.isoformat(),
            "days_between_conservative_publication_end_and_earliest_160_month_endpoint":
                (needed_date - tongji_pub_max).days,
            "reported_two_year_survival_compatible_with_earlier_median_plateau": True,
        },
        "fudan_missingness_and_ordinary_wald_check": {
            "study_n": 96,
            "diameter_field_missing_count": 15,
            "grade_field_missing_count": 41,
            "diameter_field_missing_percent": as_percent(F(15,96)),
            "grade_field_missing_percent": as_percent(F(41,96)),
            "number_with_both_fields_known_min_max": both_available,
            "diameter_missing_adjusted_beta": beta,
            "diameter_missing_adjusted_se": se,
            "display_inputs_recomputed_hr": round(exp(beta), 9),
            "display_inputs_recomputed_wald_chi_square": round((beta/se)**2, 9),
            "display_inputs_recomputed_wald_p": round(erfc(beta / (se*sqrt(2))), 9),
            "display_inputs_recomputed_95_percent_ci": rr,
            "algebraic_envelopes_allowing_rounding": expanded_wald,
        },
        "bjs_table_6_and_prose_counterfactual": {
            "article_stated_radiation_surgery_count": 12,
            "article_stated_recurrence_count": 8,
            "article_stated_recurrence_percent": 33.3,
            "actual_row_recurrence_count": 4,
            "actual_row_nonrecurrence_count": 8,
            "table_recorded_cells": bjs_actual,
            "using_article_prose_numerator_only": bjs_text_as_numerator,
            "entire_secondary_relapse_cohort_recurrence_percent": as_percent(F(38,71)),
            "share_of_all_38_events_on_surgery_only_row": as_percent(F(32,38)),
        },
    }
    assert tongji_span == 149 and tongji_residual == 30 and needed_date > tongji_pub_max
    assert bjs_actual["percentage_point_difference"] < 0 < bjs_text_as_numerator["percentage_point_difference"]
    assert round(bjs_actual["first_percentage"], 1) == 33.3
    assert expanded_wald["ci_upper_range"][0] <= 76.43 <= expanded_wald["ci_upper_range"][1]
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
