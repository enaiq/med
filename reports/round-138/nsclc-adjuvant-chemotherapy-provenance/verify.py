#!/usr/bin/env python3
"""Offline checks confined to published trial aggregates and rounded values."""
from argparse import ArgumentParser
from pathlib import Path
from math import erfc, log, sqrt
import json


def printed_members(age):
    return [age < 69, 65 <= age <= 69, age > 70]


def original_members(age):
    return [age < 65, 65 <= age <= 69, age >= 70]


def wald_min_p(hr, lo, hi):
    # Two-place printed HR/CI under the same two-sided log-Wald procedure.
    # Minimum interval log width is obtained with the high lower CI and low upper CI.
    se_min=log((hi-.005)/(lo+.005))/(2*1.959963984540054)
    z_max=max(abs(log(hr-.005)),abs(log(hr+.005)))/se_min
    return erfc(z_max/sqrt(2))


def run(d):
    j,a,c,l=d["jbr"],d["age"],d["calgb"],d["lace"]
    g=range(a["integer_age_grid"][0],a["integer_age_grid"][1]+1)
    old_cohort=sum(l["with_full_BLT_but_other_analytical_numbers"])
    ana_cohort=sum(l["analysis_trial_numbers"])
    assert sum(a["original_group_counts"]) == ana_cohort == l["total_published"] == 4584
    assert old_cohort-ana_cohort==sum(l["BLT_incomplete_or_neoadj"])
    assert l["with_full_BLT_but_other_analytical_numbers"][-1]-sum(l["BLT_incomplete_or_neoadj"])==l["analysis_trial_numbers"][-1]
    assert c["tlcr_body_OS_percent"]==c["tlcr_table_OS_percent"][::-1]
    assert c["tlcr_os_hazard_ratio_interval_level"][:3]==c["abstract_54m_os_hazard_ratio_interval_level"][:3]
    assert c["tlcr_os_hazard_ratio_interval_level"][3]!=c["abstract_54m_os_hazard_ratio_interval_level"][3]
    assert j["CSCO_upper_comparison_P"]==j["upper_group_HR_CI_P"][3]
    assert j["cn_P_assigned_to_upper_group"]==j["size_interaction_P"]
    calc_p=wald_min_p(*j["upper_group_HR_CI_P"][:3])
    assert calc_p>.11 and calc_p>j["cn_P_assigned_to_upper_group"]
    assert all(sum(original_members(i))==1 for i in g)
    return {
      "JBR": {
        "original_IB_size_interaction_P":j["size_interaction_P"],
        "original_larger_IB_group_test_P":j["upper_group_HR_CI_P"][3],
        "original_smaller_IB_group_test_P":j["lower_group_HR_P"][1],
        "reported_domestic_P_equal_to_actual_interaction_P":True,
        "two_sided_log_wald_conservative_min_P":round(calc_p,10),
        "first_article_IB_group_P":j["initial_stage_IB_P"],
        "first_article_distinct_OS_P_labels":{"unadjusted":j["primary_initial"][3],"interim_adjusted":j["initial_interim_adjusted_P"],"fixed_5y":j["initial_fixed_5y_P"]},
      },
      "LACE_age": {
        "printed_overlapping_integer_age_labels":[i for i in g if sum(printed_members(i))>1],
        "printed_integer_age_labeled_in_no_group":[i for i in g if sum(printed_members(i))==0],
        "original_age_group_total":sum(a["original_group_counts"]),
      },
      "CALGB": {
        "TLCR_table_chemo_minus_observation_5y_pp":c["tlcr_table_OS_percent"][0]-c["tlcr_table_OS_percent"][1],
        "TLCR_text_chemo_minus_observation_5y_pp":c["tlcr_body_OS_percent"][0]-c["tlcr_body_OS_percent"][1],
        "ASCO_54m_chemo_minus_observation_5y_pp":c["abstract_54m_5y_percent"][0]-c["abstract_54m_5y_percent"][1],
        "JCO_74m_chemo_minus_observation_5y_pp":c["article_74m_5y_percent"][0]-c["article_74m_5y_percent"][1],
        "TLCR_CI_label_minus_54m_original_label_pp":c["tlcr_os_hazard_ratio_interval_level"][3]-c["abstract_54m_os_hazard_ratio_interval_level"][3],
        "ASCO_54m_whole_curve_vs_fixed_time_P":[c["abstract_54m_tests"]["whole_followup_P"],c["abstract_54m_tests"]["fixed_5y_P"]],
        "JCO_74m_whole_curve_vs_fixed_time_P":[c["article_74m_os_P"],c["article_74m_fixed_5y_P"]],
        "news_matches_TLCR_body_but_not_ASCO_meeting_values":c["historical_independent_news_5y_percent"]==c["tlcr_body_OS_percent"]!=c["abstract_54m_5y_percent"],
      },
      "LACE": {
        "published_included_total":ana_cohort,
        "substituting_full_BLT_roster_only":old_cohort,
        "difference_equals_exclusions":old_cohort-ana_cohort,
        "BLT_included_after_exclusions":l["analysis_trial_numbers"][-1],
        "vinorelbine_substudy_as_fraction_of_all":round(l["vinorelbine_comparison_n"]/ana_cohort,10),
      }
    }


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--source-values",type=Path,default=Path(__file__).parent/"source-values.json")
    opts = ap.parse_args()
    print(json.dumps(run(json.loads(opts.source_values.read_text(encoding="utf-8"))),indent=2,sort_keys=True))
