#!/usr/bin/env python3
"""Recompute published aggregate comparisons; no network or case records."""
import json
import sys
from fractions import Fraction as F
from math import exp
from pathlib import Path


def ceil(x):
    return -(-x.numerator // x.denominator)


def decimal_bounds(display):
    precision = len(display.partition(".")[2])
    h = F(1, 2 * 10 ** precision)
    x = F(display)
    return x - h, x + h


def matching_counts(display, denominator):
    lo, hi = decimal_bounds(display)
    return range(max(0, ceil(lo * denominator / 100)),
                 min(denominator + 1, ceil(hi * denominator / 100)))


def rate(n, d):
    return round(100 * n / d, 8)


def chi2_table(rows):
    row_tot = [sum(row) for row in rows]
    col_tot = [sum(col) for col in zip(*rows)]
    n = sum(row_tot)
    x = 0.0
    for r, rn in zip(rows, row_tot):
        for cell, cn in zip(r, col_tot):
            e = rn * cn / n
            x += (cell - e) ** 2 / e
    df = (len(rows) - 1) * (len(col_tot) - 1)
    assert df in (2, 4)
    return {"chi_square": round(x, 8), "df": df,
            "p": round(exp(-x / 2) * (1 + x / 2 if df == 4 else 1), 8)}


inp = json.load(sys.stdin if "--stdin" in sys.argv else
                Path(__file__).with_name("aggregate-inputs.json").open(encoding="utf-8"))
xia, gc, tg = (inp[k] for k in ["xia_2015", "huang_HERGC_2018", "ToGA_screening"])
site = xia["table2_site_row_cells_IHC_low_2plus_3plus"]
binary = [[row[1] + row[2], row[0]] for row in site]
alt = [[row[1] + row[2], n - row[1] - row[2]]
       for row, n in zip(site, xia["table2_site_heading_n"])]
distal_matches = [n for n in range(max(site[2]), xia["surgical_specimen_total"] + 1)
                  if all(x in matching_counts(v, n)
                         for x, v in zip(site[2], xia["table2_distal_cell_display_pct"]))]
assert distal_matches == [168]

n = xia["paired_patients"]
ag, high, low = xia["reported_ordinal_equal_higher_lower"]
assert ag + high + low == n
disp = xia["reported_binary_pct"]
paired_matches = []
pair_se_acc_bounded = []
acc_counts = list(matching_counts(disp["overall_agreement"], n))
for p in range(1, n):
    m = n - p
    for tp in matching_counts(disp["sensitivity"], p):
        fn = p - tp
        for tn in matching_counts(disp["specificity"], m):
            paired_matches.append([tp, fn, m - tn, tn])
        for k in acc_counts:
            tn = k - tp
            fp = m - tn
            if 0 <= tn <= m and 0 <= fp <= high and fn <= low:
                pair_se_acc_bounded.append([tp, fn, fp, tn])
assert not paired_matches
assert len(pair_se_acc_bounded) == 1

ng = gc["aggregate_results"]
g_ihc2 = gc["IHC2_results"]
b = {}
for label, d in gc["consensus_2023_public_reproduction_IHC_display_pct"].items():
    vals = matching_counts(d, ng)
    b[label] = [vals.start, vals.stop - 1]
assert b["2+"][0] <= g_ihc2 <= b["2+"][1]
unrestricted_total = [sum(k[i] for k in b.values()) for i in (0, 1)]
anchored_total = [unrestricted_total[i] - b["2+"][i] + g_ihc2 for i in (0, 1)]
tot_lower, tot_upper = [sum(decimal_bounds(v)[i] for v in
                           gc["consensus_2023_public_reproduction_IHC_display_pct"].values())
                         for i in (0, 1)]
assert tot_upper < 100 and anchored_total[1] < ng

x = {
    "xia_2015": {
        "site_totals_from_cells": [sum(r) for r in site],
        "site_grand_total_from_cells": sum(map(sum, site)),
        "site_grand_total_from_headings": sum(xia["table2_site_heading_n"]),
        "distal_denominators_matching_three_printed_cell_rates": distal_matches,
        "binary_2plus_or_3plus_pct_from_cells": [rate(*[p, p + q]) for p, q in binary],
        "pearson_test_on_binary_rows_from_cells": chi2_table(binary),
        "pearson_test_on_binary_rows_if_heading_totals_hold_and_positives_unchanged": chi2_table(alt),
        "pearson_test_on_three_ordinal_classes_from_cells": chi2_table(site),
        "N1_percentage_3plus_from_count": rate(*xia["table2_N1_3plus_count_denominator"]),
        "paired_integer_matches_sensitivity_and_specificity_at_n101": paired_matches,
        "paired_correct_count_from_77_2pct": acc_counts,
        "paired_ordinal_agreement_pct": rate(ag, n),
        "four_cells_if_sensitivity_and_agreement_and_ordinal_directions_are_held": [{
            "TP_FN_FP_TN": q, "conditional_specificity_pct": rate(q[3], q[2] + q[3])
        } for q in pair_se_acc_bounded]
    },
    "Huang_HERGC_2018_and_2023_quoted_compatibility_check": {
        "source_observed_positive_pct": rate(gc["reported_positive"], ng),
        "IHC2_rate_pct": rate(g_ihc2, ng),
        "IHC2_retested_ISH_pct": rate(gc["IHC2_with_ISH"], g_ihc2),
        "IHC2_without_recorded_ISH_count": g_ihc2 - gc["IHC2_with_ISH"],
        "reported_four_IHC_pct_sum": float(sum(map(F, gc["consensus_2023_public_reproduction_IHC_display_pct"].values()))),
        "possible_actual_percentage_sum_interval_upper_excluded": [float(tot_lower), float(tot_upper)],
        "each_IHC_category_if_same_denominator_count_bounds": b,
        "total_four_category_count_after_fixing_IHC2_to_original_count": anchored_total,
        "residual_count_if_shared_denominator_and_IHC2_is_source_count": [
            ng - anchored_total[1], ng - anchored_total[0]
        ],
    },
    "ToGA_original_control": {
        "screened_either_measured_both_measured_counts": [tg["screened"], tg["either_measured"], tg["both_measured"]],
        "broad_positive_pct_successful_either_method": rate(tg["broad_positive"], tg["either_measured"]),
        "strict_IHC3_or_IHC2_and_FISH_positive_in_double_test_subset": (
            tg["both_measured_all_IHC3"] + tg["both_measured_IHC2_FISH_positive"]
        ),
    }
}
print(json.dumps(x, indent=2, sort_keys=True))
