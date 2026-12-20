#!/usr/bin/env python3
"""Public aggregate arithmetic for NSABP B-06 and Milan I. Standard library only."""
from fractions import Fraction
from pathlib import Path
import json

ledger = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
b, a, m = ledger["B06"], ledger["NCI_precedent"], ledger["Milan_I"]
s = b["ipsilateral_first_recurrence"]

def interval(pct_tenths):
    # Printed 143 means 14.3%; output probability precision, not percent.
    return Fraction(2 * pct_tenths - 1, 2000), Fraction(2 * pct_tenths + 1, 2000)

def ceiling(q):
    return -(-q.numerator // q.denominator)

def compatible_counts(n, total_rate, time_share):
    cap = interval(total_rate)[1]
    windows = [interval(label) for label in time_share]
    all_compositions = []
    passing_compositions = []
    for n_events in range(1, n + 1):
        i_rng = range(ceiling(n_events * windows[0][0]), ceiling(n_events * windows[0][1]))
        j_rng = range(ceiling(n_events * windows[1][0]), ceiling(n_events * windows[1][1]))
        for i in i_rng:
            for j in j_rng:
                k = n_events - i - j
                if 0 <= k and windows[2][0] <= Fraction(k, n_events) < windows[2][1]:
                    row = [n_events, i, j, k]
                    all_compositions.append(row)
                    if Fraction(i + j, n) < cap:
                        passing_compositions.append(row)
    return dict(
        at_baseline=n,
        rounded_only_compositions=len(all_compositions),
        maximum_first_ten_year_observed_events=ceiling(cap * n) - 1,
        candidate_total_then_three_bins=passing_compositions,
    )

def fstr(x):
    return format(x, ".8f")

arms = [compatible_counts(n, rate, shares) for n, rate, shares in zip(
    s["negative_margin_n"], s["first_cumulative_incidence_20year_pct_tenths"], 
    s["first_recurrence_among_three_time_bins_pct_tenths"])]
missing = b["randomized"] - b["primary_analysis"]
out = {
    "B06 denominators": {
        "Randomized less no follow-up": b["randomized"] - b["unavailable_followup"],
        "Follow-up group less ineligible": b["followup_cohort"] - b["ineligible"],
        "Eligible with follow-up less declined and unknown nodes": b["eligible_with_followup"] - b["declined_assignment"] - b["nodal_status_unknown"],
        "Three efficacy arms sum": sum(b["analysis_arm_n"]),
        "Difference from randomized to main analysis": missing,
        "Difference expressed as percent of randomized": fstr(float(Fraction(100 * missing, b["randomized"]))),
        "Margins-negative lumpectomy arms separately": [n - q for n, q in zip(b["analysis_arm_n"][1:], s["positive_margin_n"])],
        "Margins-negative lumpectomy arms sum": sum(s["negative_margin_n"]),
        "Difference in printed cumulative recurrence percentage points": str(Fraction(s["first_cumulative_incidence_20year_pct_tenths"][0] - s["first_cumulative_incidence_20year_pct_tenths"][1], 10)),
    },
    "B06 conditional integer boundary": dict(zip(s["arms_order"], arms)),
    "Milan I independent check": {"sum of randomized arms": sum(m["arm_n_radical_and_conservation"]), "reported randomized": m["n_randomized"]},
    "NCI previous historical audit point-count closure": {
        "sum of announced point categories": sum(a["counts_verified_unverified_discrepant"]),
        "announced total checked": a["all_items"]
    },
}
assert out["B06 denominators"]["Randomized less no follow-up"] == b["followup_cohort"]
assert out["B06 denominators"]["Three efficacy arms sum"] == b["primary_analysis"]
assert out["B06 denominators"]["Margins-negative lumpectomy arms separately"] == [570, 567]
assert arms[0]["candidate_total_then_three_bins"] == [[198,145,36,17],[209,153,38,18],[220,161,40,19]]
assert arms[1]["candidate_total_then_three_bins"] == [[78,31,23,24]]
assert sum(a["counts_verified_unverified_discrepant"]) == a["all_items"]
print(json.dumps(out, indent=2))
