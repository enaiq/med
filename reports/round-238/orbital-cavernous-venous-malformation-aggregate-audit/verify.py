#!/usr/bin/env python3
"""Replay published aggregate denominators and age-display arithmetic."""
from fractions import Fraction as F
from json import dumps

n_a, n_b = 9, 26
n = n_a + n_b
assert n == 35
m_a, m_b, m_whole = F("44.7"), F("43.0"), F("43.3")
eps = F(".05")
weighted = (n_a*m_a+n_b*m_b)/n
weighted_range = (weighted-eps,weighted+eps)
whole_range = (m_whole-eps,m_whole+eps)
assert weighted_range[0] > whole_range[1]

rate = lambda k, m: float(F(100*k,m))
assert sum((3,11))==14 and sum((2,7))==9 and sum((3,6))==9
assert 22+34==56
out = {
  "tongren_printed_complication_fields": {
    "group_n": n,
    "abstract_and_results_count_described_as_complications": 9,
    "abstract_overall_and_table1_complications_count": 14,
    "table1_complications_counts_by_type": [3,11],
    "table1_vision_decrease_counts_by_type": [2,7],
    "table1_no_visual_change_counts_by_type": [3,6],
    "percent_9_of_35": rate(9,n), "percent_14_of_35": rate(14,n),
    "observed_gap_in_printed_counts": 5
  },
  "tongren_age_means_if_complete_same_group": {
    "type_counts": [n_a,n_b],
    "published_type_means": [float(m_a),float(m_b)],
    "published_overall_mean": float(m_whole),
    "weighted_mean_from_display_values": float(weighted),
    "weighted_mean_rounding_envelope": [float(x) for x in weighted_range],
    "printed_overall_mean_rounding_envelope": [float(x) for x in whole_range],
    "gap_between_envelopes_years": float(weighted_range[0]-whole_range[1])
  },
  "separate_sichuan_adult_reference": {
    "adults": 56, "published_age_range_years": [23,73], "published_sex_counts": [22,34]
  }
}
print(dumps(out,indent=2))
