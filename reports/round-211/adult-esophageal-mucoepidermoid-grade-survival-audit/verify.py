"""Recalculate published adult-cohort aggregates. Python 3; standard library."""
import json
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import erfc, exp, sqrt

DENOMS = (58, 5028, 58, 58)
COLUMNS = ("original_EMEC", "original_ESCC", "matched_EMEC", "matched_ESCC")
ROWS = [["sex_male",[[36,62.1],[3731,74.2],[36,62.1],[35,60.3]]],["sex_female",[[22,37.9],[1297,25.8],[22,37.9],[23,39.7]]],["age_le_60",[[32,55.2],[3058,60.8],[32,55.2],[32,55.2]]],["age_gt_60",[[26,44.8],[1970,39.2],[26,44.8],[26,44.8]]],["site_upper",[[10,17.2],[655,13],[10,17.2],[7,12.1]]],["site_middle",[[39,67.2],[3544,70.5],[39,67.2],[43,74.1]]],["site_lower",[[9,15.2],[829,16.5],[9,15.2],[8,13.8]]],["length_le_4",[[22,37.9],[1771,35.2],[22,37.9],[20,34.5]]],["length_gt_4",[[36,62.1],[3257,64.8],[36,62.1],[38,65.5]]],["grade_1",[[17,29.3],[1520,30.2],[17,29.3],[15,30.2]]],["grade_2",[[28,48.3],[2797,55.6],[28,48.3],[30,55.6]]],["grade_3",[[13,22.4],[711,14.1],[13,22.4],[13,14.1]]],["pN0",[[43,74.1],[2543,50.6],[43,74.1],[44,75.9]]],["pN_positive",[[15,25.9],[2485,49.4],[15,25.9],[14,24.1]]]]

def round_pct(count, denominator, places=1):
    q = Decimal(1).scaleb(-places)
    return float((100 * Decimal(count) / denominator).quantize(q, rounding=ROUND_HALF_UP))

def numerators(denominator, p):
    return [n for n in range(denominator + 1) if round_pct(n, denominator) == p]

def pearson(groups):
    n = sum(map(sum, groups))
    margins = [sum(v) for v in zip(*groups)]
    chi = 0.0
    for g in groups:
        for observed, m in zip(g, margins):
            e = m * sum(g) / n
            chi += (observed - e) ** 2 / e
    dof = (len(groups) - 1) * (len(margins) - 1)
    if dof == 1:
        p = erfc(sqrt(chi / 2))
    elif dof == 2:
        p = exp(-chi / 2)
    else:
        raise ValueError(dof)
    return {"chi_squared": chi, "df": dof, "p_two_sided_association": p}

group_intervals = [(0, 2), (2, 4), (4, 7), (7, 9), (9, 12), (12, 14)]
assert len(ROWS) == 14
assert all(sum(ROWS[i][1][j][0] for i in range(first, end)) == d
           for first, end in group_intervals for j, d in enumerate(DENOMS))
mismatches = [
    {"row": name, "column": col, "count": count,
     "denominator": d, "printed_pct": printed,
     "recalculated_pct": round_pct(count, d)}
    for name, row in ROWS for col, d, (count, printed) in zip(COLUMNS, DENOMS, row)
    if round_pct(count, d) != printed
]
assert len(mismatches) == 5

grade = [row for name, row in ROWS if name.startswith("grade_")]
def counts(j):
    return [row[j][0] for row in grade]
def printed(j):
    return [row[j][1] for row in grade]

assert printed(1) == printed(3)
assert counts(1) != counts(3)
main_grade_tests = [
    pearson([counts(a), counts(b)]) for a, b in ((0,1),(2,3))
]
assert [round(t["p_two_sided_association"], 3) for t in main_grade_tests] == [.189, .908]

def km_event_counts(printed_pct, n, max_early_censor):
    low, high = (Fraction(str(printed_pct)) + off for off in (Fraction(-1,20), Fraction(1,20)))
    ans = []
    for d in range(n + 1):
        # Extremes put all permissible early censoring first, or all after deaths.
        actual_censor_bound = min(max_early_censor, n - d)
        lo = 100 * Fraction(n - actual_censor_bound - d, n - actual_censor_bound)
        hi = 100 * Fraction(n - d, n)
        if lo <= high and low <= hi:  # Closed print band, conservative.
            ans.append(d)
    return ans

abs_os = [Decimal(s) for s in ("85.4", "52.1", "37.0", "31.0")]
body_os = [Decimal(s) for s in ("87.5", "54.2", "39.2", "33.6")]
first_year_events = [km_event_counts(seq[0], 48, 2) for seq in (abs_os, body_os)]
assert first_year_events == [[7], [6]]
deltas = [body - abst for abst, body in zip(abs_os, body_os)]
assert min(deltas) > Decimal("0.1")
grade_matched_rebuilt = [round_pct(x, 58) for x in counts(3)]
assert grade_matched_rebuilt == [25.9, 51.7, 22.4]

res = {
    "shantou_2022": {
        "comparison_flow_check": [5558, 477, 53, 5558 - 477 - 53],
        "within_six_blocks_checked_cells": len(ROWS) * 4,
        "matching_count_percent_cells": len(ROWS) * 4 - len(mismatches),
        "mismatches": mismatches,
        "original_ESCC_grade_counts": counts(1),
        "matched_ESCC_grade_counts": counts(3),
        "both_printed_ESCC_grade_pct": printed(3),
        "matched_ESCC_grade_recalculated_pct": grade_matched_rebuilt,
        "grade_pearson_by_original_then_matched": main_grade_tests,
        "female_at_39_7_with_denominator_58_implies": numerators(58, 39.7),
        "printed_25_0_compatible_numerators_at_58": numerators(58, 25.0),
        "original_EMEC_female_pct_from_22_of_58": round_pct(22,58),
        "matched_ESCC_female_pct_from_23_of_58": round_pct(23,58),
        "original_EMEC_pN_positive_pct_from_15_of_58": round_pct(15,58),
        "original_ESCC_nodal_status_positive_control": round_pct(2485,5028)
    },
    "hebei_2024": {
        "years": [1,3,5,10],
        "abstract_OS_pct": [float(x) for x in abs_os],
        "results_OS_pct": [float(x) for x in body_os],
        "results_minus_abstract_pct_points": [float(x) for x in deltas],
        "minimum_gaps_allowing_both_roundings_pct_points": [float(x-Decimal("0.1")) for x in deltas],
        "results_and_discussion_medians_months": [48,38],
        "discussion_tenth_year_pct": 31.0,
        "max_surgery_date_to_admin_cutoff_days": (date(2023,10,15)-date(2020,12,31)).days,
        "first_year_event_candidates_if_ordinary_KM_n48_and_at_most_two_early_censors": {
            "abstract": first_year_events[0], "results": first_year_events[1]
        },
        "citation_ref_11_reported_pct": 25.0,
        "citation_ref_11_baseline_nodal_count_and_denom": [15,58]
    }
}
print(json.dumps(res, indent=2, ensure_ascii=False) + "", end="\n")
