#!/usr/bin/env python3
"""Recompute published aggregate evidence; Python standard library only."""
import json
from fractions import Fraction as F


def ratios(rate, max_n, scale=1000):
    """Integer k/n in the nearest-rounding cell for a scaled proportion."""
    return [(k, n) for n in range(1, max_n + 1) for k in range(n+1)
            if (2*rate-1)*n <= 2*scale*k < (2*rate+1)*n]


def common(rows):
    return sorted(set.intersection(*[{n for k, n in v} for v in rows]))


def pct(k,n):
    return round(100*k/n, 9)


def weighted(rows):
    return float(sum(n*F(mean) for n,mean in rows) / sum(n for n,mean in rows))


# WANG_44: paragraph vs aggregate age table; nearby units are independently printed.
old_correct = [k for k,n in ratios(61,44,100) if n == 44]
w = {
    "older_text_numerator":39,"older_table_numerator":27,"age_groups_total":27+17,
    "older_text_arithmetic_pct":pct(39,44),"older_table_arithmetic_pct":pct(27,44),
    "numerator_rounding_to_reported_integer_61_for_n44":old_correct,
    "measured_size_total":sum([19,18,2]),"size_partition_with_missing":sum([19,18,2,5]),
    "followup_partitions_pct":[pct(x,44) for x in (12,22,10)],
    "outcomes_local_distant_death_pct":[pct(x,44) for x in (3,8,4)],
    "surgery_table_total":sum([14,6,4,4,13,2,1]),
    "surgery_total_if_extra_text_group_disjoint":sum([14,6,4,4,13,2,1])+4,
}
assert old_correct == [27] and w["surgery_table_total"] == 44
assert [round(s,1) for s in w["outcomes_local_distant_death_pct"]] == [6.8,18.2,9.1]

# XIAN_97: accepted early-view abstract and nominal design arm counts.
events = [ratios(i,97) for i in (58,163,58)]
marginals = [ratios(i,97) for i in (768,862,982)]
surgery = [ratios(i,97) for i in (487,513)]
common_event = common(events)
compatible_events = [[k for k,n in v if n == common_event[0]] for v in events]
neg_triples = [(a,b,c) for a in marginals[0] for b in marginals[1] for c in marginals[2]]
lower_neg = max(0,min(sum(a[0] for a in triple)-2*97 for triple in neg_triples))
upper_neg = max(min(a[0] for a in triple) for triple in neg_triples)
xian = {
    "publication_total":86+11,"historical_published_records":86,
    "outcome_count_denominator_options":events,
    "all_three_common_denominator":common_event,
    "outcome_numerators_if_common":compatible_events,
    "outcome_options_at_97":[[k for k,n in v if n==97] for v in events],
    "receptor_negative_count_denominator_options":marginals,
    "receptor_negative_common_denominator":common(marginals),
    "receptor_simultaneously_observed_negative_sharp_count_range":[lower_neg,upper_neg],
    "surgery_rates_common_denominator_control":common(surgery)
}
assert common_event == [86] and compatible_events == [[5],[14],[5]]
assert xian["outcome_options_at_97"] == [[], [], []] and common(marginals) == []
assert [lower_neg,upper_neg] == [0,56] and common(surgery) == [39,76,78]
assert 43+25 <= 97  # possible disjoint lower witness
assert [63,56,56] == [next(k for k,n in v if n==d) for v,d in zip(marginals,[82,65,57])]

# CHEN_167: reports outside the 35 recorded events are only the complement.
b_full,m_full,e_full = 47,38,20
b_met,m_met,e_met = 14,8,3
miss_met = 35 - (b_met+m_met+e_met)
miss_outside = 167 - (b_full+m_full+e_full) - miss_met
recurrences = b_met+m_met, e_met
denoms = b_full+m_full, e_full
rr = [F(recurrences[0]+x,denoms[0]+x+y) /
      F(recurrences[1]+miss_met-x,denoms[1]+miss_met-x+miss_outside-y)
      for x in range(miss_met+1) for y in range(miss_outside+1)]
c = {
    "marker_partition_34_35_24_total":34+35+24,
    "er_negative_union_if_inclusive_pct":pct(35,93),
    "er_negative_union_if_disjoint_pct":pct(34+35,93),
    "malignancy_component_marked_total":sum(denoms),
    "marked_reported_metastasis_total":sum(recurrences),
    "unmarked_counts_reported_metastatic_and_other":[miss_met,miss_outside],
    "marked_component_group_reported_metastasis_pct":[pct(a,b) for a,b in zip(recurrences,denoms)],
    "reported_metastasis_risk_ratio_range_sensitivity":[float(min(rr)),float(max(rr))],
    "reported_metastasis_risk_ratio_range_exact":[str(min(rr)),str(max(rr))],
    "aggregate_partitions_examined":len(rr),
    "weighted_mitotic_average_control":weighted([(76,"10.9"),(13,"14.6")]),
    "weighted_proliferation_marker_control":weighted([(41,"35.1"),(7,"43.4")]),
}
assert c["reported_metastasis_risk_ratio_range_exact"] == ["660/1781","768/95"]
assert len(rr)==583
assert round(c["weighted_mitotic_average_control"],1) == 11.4
assert round(c["weighted_proliferation_marker_control"],1) == 36.3
print(json.dumps({"frontiers_44":w,"bcr_97":xian,"abs_167":c},sort_keys=True,indent=2))
