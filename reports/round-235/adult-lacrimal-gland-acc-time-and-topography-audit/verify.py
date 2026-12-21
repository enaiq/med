#!/usr/bin/env python3
"""Replay public recurrence bounds, publication arithmetic and printed code mapping."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from json import dumps
from math import ceil, floor, prod

n = 24
early_observed = 8
km_pct = F("27.9")
rounding_half_pp = F("0.05")
lo, hi = ((km_pct - rounding_half_pp)/100, (km_pct + rounding_half_pp)/100)

# With no delayed entry, censoring cannot increase the risk set. A time with
# multiple events can be represented by consecutive events at that time.
# The i-th event risk size is at most n-i+1. Thus the cumulative KM estimate
# is at least the ordinary event fraction d/n.
km_lower_bound = F(early_observed, n)
max_events = floor(n * hi)
assert F(max_events + 1, n) >= hi
assert (n - early_observed) == int(24 * (1 - km_lower_bound))

# Enumerate distinct descending risk sizes after allowing arbitrary censoring.
# Sorting them in ascending order gives the same product. Compute the logical
# possibilities for the published interval, not the underlying records.
fits = Counter()
for d in range(max_events + 1):
    for risks in combinations(range(1, n+1), d):
        den = prod(risks)
        fail = den - prod(r-1 for r in risks)
        if lo.numerator * den <= fail * lo.denominator and fail * hi.denominator < hi.numerator * den:
            fits[d] += 1
assert fits[max_events] > 0
assert km_lower_bound > hi
min_n_for_eight = floor(early_observed/hi) + 1

pct_display = F("55.5")
pc_lo, pc_hi = pct_display-F("0.05"), pct_display+F("0.05")
stage_early_n, stage_late_n = 20, 4
stage_early_recurrence, stage_late_recurrence = 11, 4
legal_n = [d for d in range(stage_early_recurrence, floor(100*stage_early_recurrence/pc_lo)+1)
           if pc_lo <= F(100*stage_early_recurrence, d) < pc_hi]
assert legal_n == []
assert stage_early_n + stage_late_n == n
assert stage_early_recurrence + stage_late_recurrence == 15
assert F(100*stage_early_recurrence, stage_early_n) == 55
assert (ceil(early_observed/hi), min_n_for_eight) == (29,29)

printed_codes = {"He_section_2_1": {"C696": "lacrimal gland"},
                 "SEER_Eye_Other": {"C696": "Orbit, NOS", "C695": "Lacrimal gland"},
                 "SEER_Summary_Stage_2018": {"C695": ["Lacrimal gland", "Lacrimal sac"]}}
assert printed_codes["He_section_2_1"]["C696"].lower() != printed_codes["SEER_Eye_Other"]["C696"].lower()
print(dumps({"shanghai": {
        "cohort": n, "published_age_range_years": [32, 83],
        "one_year_count_from_diagnosis_printed": early_observed,
        "one_year_count_percent": float(100 * km_lower_bound),
        "one_year_KM_percent_printed": float(km_pct),
        "rounding_KM_percent_interval_lower_closed_upper_open": [float(100*lo),float(100*hi)],
        "conditional_max_events": max_events,
        "minimum_count_difference": early_observed-max_events,
        "minimum_initial_n_for_eight_events_and_display": min_n_for_eight,
        "compatible_ordered_risk_size_profiles_by_event_count": dict(sorted(fits.items())),
        "early_stage_n": stage_early_n, "early_stage_recurrences": stage_early_recurrence,
        "early_stage_recurrence_percent_replayed": float(F(100*stage_early_recurrence,stage_early_n)),
        "early_stage_recurrence_percent_printed": float(pct_display),
        "integer_denominator_candidates_11_and_55_5_percent": legal_n,
        "late_stage_n": stage_late_n, "late_stage_recurrences": stage_late_recurrence,
        "whole_cohort_recurrence_total": stage_early_recurrence+stage_late_recurrence,
        "basaloid_subtype_count_results_vs_discussion": [2,0]},
        "printed_topography_labels": printed_codes}, indent=2))
