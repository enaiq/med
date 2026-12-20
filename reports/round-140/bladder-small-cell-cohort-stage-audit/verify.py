#!/usr/bin/env python3
"""Offline checks of published aggregate counts, without participant data."""
from fractions import Fraction
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist
import json
import sys


CN_TOTALS=((4,2,1),(9,4,1),(10,7,7),(7,5,5))
EN_TOTALS=((6,4,3),(10,4,1),(18,11,11),(7,5,5))
CN_SUBROWS=(3,4,5,6)
EN_SUBROWS=(4,4,7,6)
# Aggregated comparison results; the underlying small cells are omitted.
ROWS=(3,4,5,5)
EQUAL=((2,2,2),(3,4,4),(2,2,2),(5,5,5))


def counts_p_match(point, lower, upper):
    q=NormalDist().inv_cdf(.975)
    se=log(upper/lower)/(2*q)
    return round(erfc(abs(log(point))/se/sqrt(2)),8)


def audit():
    assert sum(x[0] for x in CN_TOTALS)==30
    assert sum(x[0] for x in EN_TOTALS)==41
    assert 3+11==14 and 4+10==14
    stage_metadata=[dict(stage=i+1, chinese_totals=list(CN_TOTALS[i]),
                         english_totals=list(EN_TOTALS[i]), chinese_subrows=CN_SUBROWS[i],
                         english_subrows=EN_SUBROWS[i], shared_type_subrows=ROWS[i],
                         equal_counts_by_column=list(EQUAL[i])) for i in range(4)]
    matched_all=sum(sum(t) for t in EQUAL)
    eligible_all=3*sum(ROWS)
    additional_late_equal_position_only=3
    early_delta_cases, early_delta_events, early_delta_deaths=1,2,2
    radical_total, radical_m0, m_field_missing, initial_m1=26,17,1,3
    min_m1_radical=radical_total-radical_m0-m_field_missing
    assert (matched_all,eligible_all)==(38,51)
    assert min_m1_radical==8 and min_m1_radical-initial_m1==5
    possible_union=range(max(14,14),min(41,14+14)+1)
    cases_if_union_14_differ=2*14-14-14
    hr_p=counts_p_match(.57,.22,1.49)
    assert round(hr_p,2)==.25
    return dict(
      publication_metadata=dict(shared_authors_n=8,chinese_author_n=10,english_author_n=10,
                  chinese_interval=['2006-11','2023-10'],english_interval=['2006-11','2023-11'],
                  chinese_pure_n=19,english_pure_n=23,displayed_both_median_OS_months=30,
                  chinese_OS_pct_at_years_1_3=[79.2,44.9],english_OS_pct_at_years_1_3=[74.8,41.4]),
      aggregate_stage_fingerprint=dict(rows=stage_metadata,
                  all_common_labels_matched_cells=matched_all, all_common_labels_cells=eligible_all,
                  late_same_position_counts_equal=18,late_same_position_counts_total=18,
                  late_same_normalized_type_counts_equal=15,late_same_normalized_type_counts_total=15,
                  common_labels_plus_one_late_same_position_equal=matched_all+additional_late_equal_position_only,
                  common_labels_plus_one_late_same_position_total=eligible_all+additional_late_equal_position_only),
      immutable_append_constraint=dict(added_in_one_common_T1_subrow=early_delta_cases,
                increases_in_aggregate_endpoints=[early_delta_events,early_delta_deaths],
                minimum_outcomes_beyond_addition_by_endpoint=
                   [max(0,i-early_delta_cases) for i in (early_delta_events,early_delta_deaths)]),
      stage_clock=dict(chinese_table3_advanced_total=7,chinese_distant_metastasis_field_n=9,
                 english_table3_advanced_total=7,english_table2_distant_metastasis_field_n=14,
                 english_distant_initial=initial_m1,english_distant_during_followup=11,
                 english_N_pathology_n=4,english_N_later_imaging_n=10,
                 english_M_recorded_n=40,radical_group_total=radical_total,
                 radical_subgroup_labeled_m0=radical_m0,
                 conditional_radical_min_M1_on_table2_encoding=min_m1_radical,
                 conditional_radical_min_after_initial_M1=min_m1_radical-initial_m1),
      union_check=dict(english_reported_abstract_either_metastasis_pct=34.14,
               english_14_of_41_pct=round(float(Fraction(1400,41)),8),
               N_and_M_each_positive=14, possible_union_count_min_max=[min(possible_union),max(possible_union)],
               binary_discordance_count_if_union_14=cases_if_union_14_differ,
               minimum_union_for_possible_distinct_binary_indicators=15,
               published_multivariable_N_HR=2.10,published_multivariable_M_HR=11.12),
      p_labels=dict(discussion_reported_p=.57,table4_full_group_hr=.57,
                    table4_full_group_cox_p=.25,table2_full_group_logrank_p=.24,
                    approximate_wald_p_from_printed_hr_and_ci=hr_p),
      histology_counts_control=dict(west_china_all_n=31,west_china_pure=8,
                 west_china_mixed=23,west_china_mixed_with_urothelial=22,
                 pct_in_mixed=round(float(Fraction(2200,23)),8),
                 pct_in_all=round(float(Fraction(2200,31)),8),
                 beijing_chaoyang_n=12,tongji_literature_n=119,tongji_insite_n=9))


def validate_blocks(data, expected_lengths):
    if not isinstance(data,list) or len(data)!=4:
        raise ValueError('Enter four published aggregate blocks.')
    for block, want in zip(data,expected_lengths):
        if not isinstance(block,list) or len(block)!=want:
            raise ValueError('Unexpected aggregate block size.')
        codes=set()
        for row in block:
            if not isinstance(row,list) or len(row)!=4 or not all(type(x) is int for x in row):
                raise ValueError('Each aggregate row needs four ordinary integer fields.')
            category,n,e,d=row
            if not (1<=category<=99 and category not in codes and 0<=e<=n<=41 and 0<=d<=n):
                raise ValueError('Invalid aggregate category or count.')
            codes.add(category)
    return data


def compare(cn,en):
    cn=validate_blocks(cn,CN_SUBROWS)
    en=validate_blocks(en,EN_SUBROWS)
    out=[]
    for i,(aa,bb) in enumerate(zip(cn,en)):
        lookup={row[0]:row[1:] for row in bb}
        shared=[(row[1:],lookup[row[0]]) for row in aa if row[0] in lookup]
        eq=[sum(a[k]==b[k] for a,b in shared) for k in range(3)]
        out.append(dict(stage=i+1, shared_rows=len(shared), equal_counts_by_column=eq,
                        fixed_append_excess_count_by_endpoint=[
                            sum(b[j]-a[j]>b[0]-a[0] for a,b in shared)
                            for j in (1,2)]))
    late=[sum(a[k]==b[k] for a,b in zip(cn[-1],en[-1])) for k in range(1,4)]
    return dict(blocks=out,late_equal_position_counts_by_column=late)


if __name__=='__main__':
    if len(sys.argv)==1:
        obj=audit()
    elif len(sys.argv)==4 and sys.argv[1]=='--compare-cells':
        obj=compare(json.loads(Path(sys.argv[2]).read_text(encoding='utf-8')),
                    json.loads(Path(sys.argv[3]).read_text(encoding='utf-8')))
    else:
        raise SystemExit('usage: python3 verify.py [--compare-cells cn.json en.json]')
    print(json.dumps(obj,ensure_ascii=False,sort_keys=True,indent=2))
