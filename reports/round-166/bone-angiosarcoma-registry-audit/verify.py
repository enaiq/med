"""Recompute published, anonymous numerical margins for the bone-angiosarcoma audit."""
import json
from math import comb, erfc, exp, gcd, inf, log, pi, sqrt

# Hao et al., Table 1. Columns are the publication's ordered levels;
# each pair of vectors is axial [row 0] and appendicular [row 1].
GROUPS = {
    "age_split": [[68, 94], [222, 74]],
    "sex": [[90, 72], [180, 116]],
    "race": [[138, 12, 12], [244, 30, 22]],
    "year": [[52, 110], [86, 210]],
    "stage": [[42, 50, 70, 0], [110, 98, 86, 2]],
    "grade": [[16, 76, 70], [38, 132, 126]],
    "surgery": [[102, 60], [56, 240]],
    "radiation": [[86, 76], [228, 68]],
}
PRINTED = {
    "sex": "0.182", "race": "0.457", "year": "0.428", "stage": "0.002",
    "grade": "0.548", "surgery": "<0.001", "radiation": "<0.001",
}


def chi_tail(x, df):
    q = erfc(sqrt(x / 2))
    if df == 1:
        return q
    if df == 2:
        return exp(-x / 2)
    if df == 3:
        return q + sqrt(2 * x / pi) * exp(-x / 2)
    raise ValueError(df)


def fixed_margin_probability_order(table):
    """Two-sided exact tail: sum probability of tables no likelier than observed."""
    first, second = table
    total_by_col = [a + b for a, b in zip(first, second)]
    n_first, n = sum(first), sum(total_by_col)
    choices = [[comb(c, i) for i in range(c + 1)] for c in total_by_col]
    observed = 1
    for x, coeffs in zip(first, choices):
        observed *= coeffs[x]
    suffix_n = [sum(total_by_col[i:]) for i in range(len(first) + 1)]

    def tail(j, left, weight):
        if j == len(total_by_col) - 1:
            if 0 <= left <= total_by_col[j]:
                w = weight * choices[j][left]
                return w if w <= observed else 0
            return 0
        return sum(
            tail(j + 1, left - x, weight * choices[j][x])
            for x in range(max(0, left - suffix_n[j + 1]), min(left, total_by_col[j]) + 1)
        )
    return tail(0, n_first, 1) / comb(n, n_first)


def categorical(table):
    nr = list(map(sum, table))
    nc = list(map(sum, zip(*table)))
    nt, k = sum(nr), len(nc)
    x, yates = 0.0, 0.0
    min_e = inf
    for i in range(2):
        for j in range(k):
            e = nr[i] * nc[j] / nt
            min_e = min(min_e, e)
            delta = abs(table[i][j] - e)
            x += delta**2 / e
            yates += max(0.0, delta - .5)**2 / e
    return {
        "pearson_chi_square": round(x, 10),
        "pearson_p": float(format(chi_tail(x, k - 1), '.13g')),
        "likelihood_order_exact_p": float(format(fixed_margin_probability_order(table), '.13g')),
        "min_expected": round(min_e, 10),
        "yates_p_if_2x2": float(format(chi_tail(yates, 1), '.13g')) if k == 2 else None,
    }


def rounding_envelope_wald(hr, lower, upper):
    z95 = 1.959963984540054
    step = .005
    narrow_se = log((upper - step) / (lower + step)) / (2 * z95)
    wide_se = log((upper + step) / (lower - step)) / (2 * z95)
    point_se = log(upper / lower) / (2 * z95)
    return {
        "summary": [hr, lower, upper],
        "printed_endpoints_log_center": round(sqrt(lower * upper), 9),
        "display_point_wald_p": round(erfc(abs(log(hr)) / (sqrt(2) * point_se)), 9),
        "p_lower": round(erfc(log(hr + step) / (sqrt(2) * narrow_se)), 9),
        "p_upper": round(erfc(log(hr - step) / (sqrt(2) * wide_se)), 9),
    }


def main():
    for matrix in GROUPS.values():
        assert list(map(sum, matrix)) == [162, 296]
    first, second = GROUPS["stage"]
    wide_stage = [first[:3], second[:3]]
    distant = [[a[2], sum(a) - a[2]] for a in (first, second)]
    distant_known = [[a[2], sum(a[:3]) - a[2]] for a in (first, second)]
    out = {
        "hao_table_1": {name: {"printed_p": PRINTED[name], **categorical(GROUPS[name])}
                        for name in PRINTED},
        "hao_stage_alternatives": {
            "localized_regional_distant_only": categorical(wide_stage),
            "distant_vs_all_remaining": categorical(distant),
            "distant_vs_remaining_known": categorical(distant_known),
            "distant_pct_axial": round(100 * first[2] / sum(first), 10),
            "distant_pct_appendicular": round(100 * second[2] / sum(second), 10),
        },
        "hao_table_1_margin_parity": {
            "variables": len(GROUPS),
            "group_count_cells": len([a for m in GROUPS.values() for row in m for a in row]),
            "odd_group_count_cells": sum(a % 2 for m in GROUPS.values() for row in m for a in row),
            "common_divisor_of_group_count_cells": gcd(*(a for m in GROUPS.values() for row in m for a in row)),
        },
        "hao_stage_calendar_budget_raw_historic_stage_a": {
            "field_last_year": 2015, "table_known": sum(first[:3]) + sum(second[:3]),
            "table_unknown": first[-1] + second[-1], "later_broad_stratum": 320,
            "max_2016_through_2019_if_complete_same_raw_field": first[-1] + second[-1],
            "max_percent_of_2000_through_2019": round(100 * (first[-1] + second[-1]) / 320, 6),
        },
        "hao_table_2_grade": {**rounding_envelope_wald(1.68, 1.10, 2.55),
                              "p_printed": .016, "radiation_p_printed": .715},
        "hao_competing_risks_coherence_check": {
            "other_cause_cif_implied_if_aligned": [round(1 - os - ca, 6)
                 for os, ca in [(0.168, 0.695), (0.382, 0.508)]],
        },
        "wang_selection_totals": {"reported_components": [127, 75], "sum": 127 + 75},
        "emsos_public_abstract": {
            "median_months": 31, "range_months": [40, 309],
            "gap_below_printed_minimum_months": 40 - 31,
            "min_gap_with_nearest_integer_rounding_months": 39.5 - 31.5,
            "earlier_two_center_followup_in_range_years": 1 <= 10 <= 25,
        },
    }
    assert out["hao_table_1"]["stage"]["pearson_p"] > .009
    assert round(out["hao_stage_alternatives"]["distant_vs_all_remaining"]["pearson_p"], 3) == .002
    assert out["hao_table_2_grade"]["p_lower"] <= .016 <= out["hao_table_2_grade"]["p_upper"]
    assert out["hao_stage_calendar_budget_raw_historic_stage_a"]["table_known"] == 456
    assert out["hao_table_1_margin_parity"]["odd_group_count_cells"] == 0
    print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
