#!/usr/bin/env python3
"""Recheck aggregate source identities, published headcounts and conditional log-Wald arithmetic."""
import json
from argparse import ArgumentParser
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist


def p_between(m,r):
    """Point, lo, hi printed to two decimal places; envelope uses independent rounding."""
    lo, hi = r
    zq=NormalDist().inv_cdf(.975)
    se=log(hi/lo)/(2*zq)
    z=log(m)/se
    se_min=log((hi-.005)/(lo+.005))/(2*zq)
    se_max=log((hi+.005)/(lo-.005))/(2*zq)
    z_max=log(m+.005)/se_min
    z_min=log(m-.005)/se_max
    return dict(central_se=se,central_z=z,central_two_sided=erfc(z/sqrt(2)),
                se_min_independent_rounding=se_min,se_max_independent_rounding=se_max,
                largest_compatible_z=z_max,smallest_compatible_z=z_min,
                smallest_two_sided_p=erfc(z_max/sqrt(2)),largest_two_sided_p=erfc(z_min/sqrt(2)))


def checks(d):
    lee, e, dc, a = (d[k] for k in ("lee","ebctcg","dcare","abcsg18"))
    num=dict(lee["n_rows"])
    total=sum(num.values())
    assert len(num)==30 and total==lee["systematic_review_reported_n"]
    bound_info={}
    used=[]
    for k in ("atac","big1_98"):
        p=lee[k]
        r=p["table1_row_ids"]
        subtotal=sum(num[ident] for ident in r)
        count=p["mother_enrolment"]
        bound_info[k]={"published_rows_n":subtotal,"maximum_independent_n":count,"duplicate_report_slots_lower_bound":subtotal-count}
        used+=r
    assert len(used)==len(set(used))
    excess=sum(x["duplicate_report_slots_lower_bound"] for x in bound_info.values())
    assert excess==42699 and total-excess==75275
    assert lee["atac"]["unallocated_row_ref43"] not in used and num["Neuner2011"]==lee["neuner_observational_n"]
    assert lee["howell_lee_hip"]==lee["howell_original_any_fractures"]
    assert lee["howell_original_hip"]!=lee["howell_lee_hip"]
    assert lee["abstract_and_pcm_risk_ratios"][1]==lee["abstract_and_pcm_risk_ratios"][3]
    a_rr, loa, hia=lee["results_risk_ratios"][1]
    envelope=p_between(a_rr,(loa,hia))
    assert envelope["smallest_two_sided_p"]>.01
    assert sum(e["type_count_by_trials"].values())==e["total_data_n"]
    assert dc["hr_positive_her2_negative"]==[1458,1460]
    neg=sum(dc["hr_positive_her2_negative"]); pop=sum(dc["randomized"])
    assert pop==4509 and neg==2918
    assert a["screened"]-a["screen_fail"]==a["randomized"]
    assert a["randomized"]-a["withdrawn"]==sum(a["itt"])==3420
    assert a["cai2_111_row_cited_doi"]!=a["cai2_111_row_corresponds"]
    return {
      "lee":{"table1_document_rows":len(num),"printed_subject_slots_reproduced":total,
          "same_mother_row_checks":bound_info,"known_overcount_at_least":excess,
          "max_distinct_under_named_lineage":total-excess,
          "study_sample_sizes_not_used_as_forest_weights":True,
          "summary_rrs":lee["abstract_and_pcm_risk_ratios"],"body_rrs":lee["results_risk_ratios"],
          "hip_log_wald_if_same_interval":{k:round(v,10) for k,v in envelope.items()},
          "atac_howell_all_fractures_percent":[round(100*k/n,8) for k,n in zip(lee["howell_original_any_fractures"],lee["howell_arm_n"])],
          "atac_howell_hip_fracture_percent":[round(100*k/n,8) for k,n in zip(lee["howell_original_hip"],lee["howell_arm_n"])]},
      "ebctcg":{"sum_both_arm_drug_trial_categories":sum(e["type_count_by_trials"].values()),
          "two_cited_category_totals":e["type_count_by_trials"]["zoledronic"]+e["type_count_by_trials"]["ibandronate"],
          "mean_scheduled_years":e["mean_scheduled_years"]},
      "dcare":{"n_randomized":pop,"known_hr_positive_her2_negative_n":neg,
          "known_hr_positive_her2_negative_pct":round(100*neg/pop,8),
          "upper_limit_double_positive_n_using_only_explicit_negative_by_her2_group":pop-neg,
          "primary_bmfs":dc["bmfs_primary"],"exploratory_first_fracture":dc["first_fracture_exploratory"],
          "upper_limit_pct_deaths_as_first_event_using_ASCO_composite_event_count":round(100*dc["bmfs_events_asco_2018"]/pop,8)},
      "abcsg18":{"randomized_and_itt":[a["randomized"],sum(a["itt"])],"received_at_least_one_dose_n":sum(a["safety_on_treatment"]),
         "five_withdrew_data":a["withdrawn"],"primary_fracture":a["primary_first_clinical_fracture"],
         "nine_year_dfs_gain_pp":round(a["dfs_9yr"][0]-a["dfs_9yr"][1],8),
         "2022_disease_estimates_in_DFS_BMFS_OS_order":[a[key] for key in ("dfs_2022","bmfs_2022","os_2022_uncensored")],
         "2024_guideline_table_actual_citation":a["cai2_111_row_cited_doi"]}}


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--values",type=Path,default=Path(__file__).with_name("source-values.json"))
    a=p.parse_args()
    print(json.dumps(checks(json.loads(a.values.read_text(encoding="utf-8"))),indent=2,sort_keys=True))
