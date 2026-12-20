"""Offline recheck of formal sinonasal carcinoma aggregate counts and endpoints."""
import json
from calendar import monthrange
from datetime import date
from fractions import Fraction as F
from math import asin, ceil, exp, log, sin, sqrt

Z95 = 1.959963984540054


def percentage(a, b):
    return round(float(F(100 * a, b)), 9)


def denominators_count_percent(count, display_pct, cap):
    center = F(display_pct)
    half = F(1, 20)
    return [n for n in range(max(1, count), cap + 1)
            if center - half <= F(100 * count, n) < center + half]


def add_months(d, delta):
    y, zero_m = divmod(12 * d.year + d.month - 1 + delta, 12)
    m = zero_m + 1
    return date(y, m, min(d.day, monthrange(y, m)[1]))


def whole_months(start, end):
    a = 12 * (end.year - start.year) + end.month - start.month
    return a if add_months(start, a) <= end else a - 1


def transformed_interval_centers(left, right, half):
    fns = {
        "probability_scale": (lambda x: x, lambda y: y),
        "log_scale": (log, exp),
        "log_cumulative_hazard": (lambda x: log(-log(x)), lambda y: exp(-exp(y))),
        "logit": (lambda x: log(x / (1 - x)), lambda y: 1 / (1 + exp(-y))),
        "arcsine_sqrt": (lambda x: asin(sqrt(x)), lambda y: sin(y)**2),
    }
    out = {}
    for n, (g, inv) in fns.items():
        center = lambda l, u: inv((g(l)+g(u))/2)
        # Each center is strictly increasing in both displayed endpoint values.
        lo, hi = center(left-half, right-half), center(left+half, right+half)
        out[n] = [round(lo, 9), round(hi, 9)]
    return out


def main():
    literature_initial = 205
    de_duped = literature_initial - 13
    literature_final = de_duped - 72
    pool = literature_final + 8
    death_in_abstract, death_in_body = 50, 57
    causes = [44, 7, 6]
    reflect_den = denominators_count_percent(50, "46.3", pool)

    point, left, right, half = .843, .776, .910, .0005
    point_hi = point + half
    widest_se = ((right + half) - (left - half)) / (2 * Z95)
    var_floor = point_hi * (1 - point_hi)
    need_n = var_floor / widest_se**2
    centers = transformed_interval_centers(left, right, half)

    local_s = F(6, 8)
    local_greenwood_se_no_preceding_censor = float(local_s) * sqrt(2 / (8 * 6))
    local_wald_raw = [
        float(local_s) - Z95 * local_greenwood_se_no_preceding_censor,
        float(local_s) + Z95 * local_greenwood_se_no_preceding_censor,
    ]
    local_wald_clipped = [max(0.0, local_wald_raw[0]), min(1.0, local_wald_raw[1])]
    xuanwu_earliest = date(2019, 1, 1)
    xuanwu_publication = date(2025, 12, 8)
    months = whole_months(xuanwu_earliest, xuanwu_publication)
    extra_days = (xuanwu_publication - add_months(xuanwu_earliest, months)).days

    out = {
        "lee_literature_and_institution": {
            "literature_first": literature_initial, "after_dedup": de_duped,
            "eligible_prior_publications": literature_final, "pool": pool,
            "prior_publication_count_printed_for_median": 118,
        },
        "lee_abstract_and_body": {
            "abstract_display_percent": 46.3,
            "abstract_count": death_in_abstract,
            "percent_for_printed_analysis_n": percentage(death_in_abstract, pool),
            "unique_denominator_through_printed_n_by_rounding": reflect_den,
            "percent_for_implied_denominator": percentage(50, 108),
            "body_count": death_in_body,
            "body_percent": percentage(death_in_body, pool),
            "cause_counts_printed": causes,
            "cause_sum": sum(causes),
            "percent_among_deaths_by_reported_causes": [percentage(a, 57) for a in causes],
            "known_cause_deaths": causes[0] + causes[2],
            "known_cause_deaths_per_body_deaths_percent": percentage(50, 57),
        },
        "lee_one_year_interval_under_standard_greenwood_wald": {
            "printed": [point, left, right],
            "largest_standard_error_with_rounding": round(widest_se, 10),
            "variance_lower_numerator": round(var_floor, 10),
            "min_continuous_n": round(need_n, 10),
            "min_initial_n": ceil(need_n),
            "wider_than_printed_se_lower_bound_at_n108": round(sqrt(var_floor / 108), 10),
            "transformed_symmetric_interval_point_envelopes": centers,
        },
        "lee_institution_greenwood_positive_control": {
            "starting_n": 8, "deaths_in_synthetic_aggregate": 2,
            "survival": float(local_s),
            "std_error": round(local_greenwood_se_no_preceding_censor, 10),
            "wald_unclipped": [round(x, 10) for x in local_wald_raw],
            "wald_clipped": [round(x, 10) for x in local_wald_clipped],
        },
        "xuanwu_calendar_conditional": {
            "included_total": 13,
            "diagnosis_frame_arbitrary_earliest": xuanwu_earliest.isoformat(),
            "publication_issue_date": xuanwu_publication.isoformat(),
            "max_whole_months_from_same_diagnosis_frame": months,
            "extra_days": extra_days,
            "printed_max_months": 130,
            "date_no_later_for_130_full_months": add_months(xuanwu_publication, -130).isoformat(),
            "outcome_in_abstract_reconciliation": 2 + 6 + 5,
        },
        "wang_tongren_review_positive_control": {
            "hospital": 15, "published": 54, "pooled": 15 + 54,
        },
    }
    assert pool == 128 and literature_final == 120
    assert sum(causes) == death_in_body and reflect_den == [108]
    assert ceil(need_n) == 112 and round(local_wald_clipped[0], 3) == .450
    assert all(hi < point-half or lo > point+half
               for name, (lo, hi) in centers.items() if name != "probability_scale")
    assert months < 84 and extra_days == 7
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
