#!/usr/bin/env python3
"""Recompute only published DFSP aggregates and rounded-summary bounds."""
import json
from fractions import Fraction as F
from math import comb, exp, floor, lgamma, log, log1p, pi, sqrt


def fisher(a, n, b, m):
    """Fixed margins, two-sided probability ordering, integer masses."""
    total = a + b
    weights = {k: comb(n, k) * comb(m, total - k)
               for k in range(max(0, total - m), min(total, n) + 1)}
    return float(F(sum(w for w in weights.values() if w <= weights[a]),
                   comb(n + m, total)))


def odds(a, n, b, m):
    point = a * (m - b) / ((n - a) * b)
    se = sqrt(1 / a + 1 / (n - a) + 1 / b + 1 / (m - b))
    return [point, point * exp(-1.96 * se), point * exp(1.96 * se)]


def p_t(t, df):
    """Two-tailed Student t: integrate symmetric central mass."""
    z = abs(t)
    norm = exp(lgamma((df + 1) / 2) - lgamma(df / 2) -
               log(df * pi) / 2)
    n = 2048
    h = z / n
    density = lambda x: norm * exp(-(df + 1) / 2 * log1p(x * x / df))
    mass = density(0) + density(z)
    mass += sum((4 if i % 2 else 2) * density(i * h) for i in range(1, n))
    return 1 - 2 * mass * h / 3


def pooled_t(n1, m1, s1, n2, m2, s2):
    df = n1 + n2 - 2
    pooled_variance = ((n1 - 1) * s1 ** 2 + (n2 - 1) * s2 ** 2) / df
    return (m1 - m2) / sqrt(pooled_variance * (1 / n1 + 1 / n2))


def count_pool(p, max_den):
    """p is the number of tenths of a percentage point."""
    for n in range(2, max_den + 1):
        floor_count = p * n // 1000
        for a in (floor_count, floor_count + 1):
            if 0 < a < n and (2 * p - 1) * n <= 2000 * a < (2 * p + 1) * n:
                yield a, n


def risk(a, n, b, m):
    point = (a / n) / (b / m)
    se = sqrt(1 / a - 1 / n + 1 / b - 1 / m)
    return [point, point * exp(-1.96 * se), point * exp(1.96 * se)]


def rr_audit(p, q, printed):
    """Both group denominators are allowed to vary, bounded by abstract totals."""
    left, right = list(count_pool(p, 225)), list(count_pool(q, 1422))
    scale = lambda vals: tuple(floor(10 * v + .5) for v in vals)
    xhits = yhits = 0
    witness = None
    for a, n in left:
        for b, m in right:
            direct = risk(a, n, b, m)
            # Keep the same four counts; compare subtype prevalence by outcome.
            by_outcome = risk(a, a + b, n - a, n + m - a - b)
            if scale(direct) == printed:
                xhits += 1
            if scale(by_outcome) == printed:
                yhits += 1
                if witness is None or n + m > sum(witness["denominators"]):
                    witness = {"denominators": [n, m], "event_counts": [a, b],
                               "prevalence_rr_and_log_wald_ci": by_outcome}
    return {
        "printed_risks_percent": [p / 10, q / 10],
        "printed_rr_and_ci": [i / 10 for i in printed],
        "crude_point_rounded_range_limits": [(2 * p - 1) / (2 * q + 1),
                                             (2 * p + 1) / (2 * q - 1)],
        "pairs_reproducing_both_rounded_risks": len(left) * len(right),
        "pairs_also_reproducing_point_and_ci_as_crude_event_rr": xhits,
        "pairs_also_reproducing_point_and_ci_as_prevalence_rr": yhits,
        "largest_combined_denominator_prevalence_rr_witness_NOT_observed": witness,
    }


or_rows = {}
for label, a, n, b, m in (
        ("age_under30_vs_ge30", 4, 69, 4, 55),
        ("male_vs_female", 4, 69, 2, 55),
        ("ki67_ge15_vs_under15", 3, 57, 3, 67),
        ("article_medication_yes_vs_no", 4, 33, 2, 91),
        ("size_under3_vs_ge3_positive_control", 3, 34, 3, 90)):
    or_rows[label] = {
        "printed_event_n_by_group": [[a, n], [b, m]],
        "recomputed_group_percents": [100 * a / n, 100 * b / m],
        "first_vs_reference_or_and_log_wald_ci": odds(a, n, b, m),
        "reference_vs_first_or_and_log_wald_ci": odds(b, m, a, n),
        "two_sided_fisher_p": fisher(a, n, b, m),
    }


def whole_percent_counts(p, n):
    return [a for a in range(n + 1) if (2 * p - 1) * n <= 200 * a < (2 * p + 1) * n]


dfsp_totals = {"cohort_results_local_events": 6, "risk_methods_events": 6,
               "risk_results_events": 6, "table4_section_event_totals": {
                   "age": 4 + 4, "sex": 4 + 2, "surgery": 5 + 2,
                   "tumor_size": 3 + 3, "histotype": 3 + 2 + 1,
                   "ki67": 3 + 3, "medication": 4 + 2}}
subtype_counts = [102, 48]
ki_count_in_table2 = 27 + 28
guo_t = {}
for key, displayed_t, df, printed_p, summaries in (
        ("table2_age", -0.139, 148, .135, (102, 29.4, 10.6, 48, 29.7, 11.8)),
        ("table3_tumor_size", -2.655, 151, .009,
         (107, 4.109, 2.256, 46, 5.296, 3.091))):
    guo_t[key] = {"published_t": displayed_t, "df": df, "published_table_p": printed_p,
                  "two_sided_p_from_printed_t": p_t(displayed_t, df),
                  "two_sided_p_extremes_from_t_rounding": [p_t(abs(displayed_t) + .0005, df),
                                                           p_t(abs(displayed_t) - .0005, df)],
                  "pooled_t_using_printed_group_summaries": pooled_t(*summaries)}
guo_t["table3_tumor_size"]["adjacent_prose_p_upper_threshold"] = .001
liang = {"local_recurrence": rr_audit(298, 137, (22, 17, 29)),
         "metastasis": rr_audit(144, 11, (55, 43, 70)),
         "dfsp_specific_death": rr_audit(147, 8, (62, 50, 78))}
peng_den = [n for n in range(1, 107) if 21 * n <= 2000 < 23 * n]
result = {
    "guo": {
        "follow_up_count": 124,
        "initial_cohort_count": 153,
        "numbers_of_local_events_by_public_location": dfsp_totals,
        "crude_odds_checks": or_rows,
        "subtype_table1_count_and_percent": [[k, 100 * k / 153] for k in subtype_counts],
        "prose_70_and_28_whole_percent_counts": [whole_percent_counts(i, 153) for i in (70, 28)],
        "ki67_high_table2": ki_count_in_table2,
        "ki67_high_possible_count_full153_given_table2": [ki_count_in_table2, ki_count_in_table2 + 3],
        "ki67_high_printed": {"diagnostic_paragraph_n153": 37, "discussion_n153": 57,
                               "table4_n124": 57},
        "t_checks": guo_t,
    },
    "liang": liang,
    "peng": {
        "published_ratio_n": [1, 106],
        "published_percent": 1.1,
        "recomputed_percent": 100 / 106,
        "one_event_n_reproducing_one_decimal_percent_1_1_up_to_106": peng_den,
        "positive_control_line_percent": {str(a): 100 * a / 106 for a in (95, 76, 57)},
    },
}
assert all(h["pairs_also_reproducing_point_and_ci_as_crude_event_rr"] == 0
           for name, h in liang.items() if name != "local_recurrence")
assert all(h["pairs_also_reproducing_point_and_ci_as_prevalence_rr"] > 0
           for h in liang.values())
assert dfsp_totals["table4_section_event_totals"]["surgery"] == 7
assert peng_den == list(range(87, 96))
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False))
