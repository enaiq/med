#!/usr/bin/env python3
"""Recompute article-level units and denominator checks without network access."""
from decimal import Decimal, ROUND_HALF_UP
from math import comb
from pathlib import Path
import json

a=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
def q(v): return round(v,10)
def pct(k,n): return q(100*k/n)
def targets(p,n,digits=0):
    d=Decimal(1).scaleb(-digits)
    t=Decimal(str(p)).quantize(d,rounding=ROUND_HALF_UP)
    return [k for k in range(n+1)
            if (Decimal(100*k)/n).quantize(d,rounding=ROUND_HALF_UP)==t]
def cp95(k,n):
    """Standard exact binomial demonstration, distinct from random-effects pooling."""
    def cdf(j,v):
        return sum(comb(n,i)*v**i*(1-v)**(n-i) for i in range(j+1))
    def inv(j,p):
        L,H=0.,1.
        for _ in range(56):
            x=(L+H)/2
            if cdf(j,x)>p:
                L=x
            else:
                H=x
        return (L+H)/2
    return [q(100*(inv(k-1,.975) if k else 0)),q(100*(inv(k,.025) if k<n else 1))]

b=a["ballinger"]; l=a["liu"]; p=a["pasoglou"]
N=b["total_individuals"]; A=b["investigable_individuals"]; B=b["neoplasm_individuals"]
M=b["malignant_individuals"]; U=b["new_localized_individuals"]; V=b["new_localized_lesions"]
F=b["investigable_lesions"]; L=b["neoplasm_lesions"]; ML=b["malignant_lesions"]
people_partition=[A-B,B-M,M-U,U]
neoplasm_lesion_partition=[L-ML,ML-V,V]
followup_lesion_partition=[F-L,*neoplasm_lesion_partition]
false_lesions=L-V
assert (sum(people_partition),sum(neoplasm_lesion_partition),sum(followup_lesion_partition))==(A,L,F)
assert false_lesions==b["published_false_positive_numerator"]
sex_strata = [[t, n, f+m, f+m-n] for t,n,f,m in b["age_strata"]]
sx = [sum(r[i] for r in b["age_strata"]) for i in [2,3]]
liu_candidate=targets(l["printed_detect_percent"],l["purported_pasoglou_trial_size"])
ballinger={
 "crude_detection_per_initial_individual_pct":pct(U,N),
 "new_localized_lesion_count_per_initial_individual_x100":pct(V,N),
 "investigation_trigger_per_initial_individual_pct":pct(A,N),
 "followup_individuals_by_outcome_order":["no_confirmed_neoplasm","nonmalignant_neoplasm_only",
                                         "malignant_but_no_new_localized_target","new_localized_target"],
 "followup_individual_partition":people_partition,
 "followup_individuals_with_target_pct":pct(U,A),
 "followup_individuals_without_target_pct":pct(A-U,A),
 "diagnosed_neoplasm_lesions_by_outcome_order":["benign","other_malignancies","new_localized_primary"],
 "diagnosed_neoplasm_lesion_partition":neoplasm_lesion_partition,
 "all_investigated_lesion_partition":{"not_diagnosed_as_neoplasm":F-L,
                                    **dict(zip(["benign_neoplasm","other_malignancies","new_localized_primary"],
                                               neoplasm_lesion_partition))},
 "printed_special_false_positive_percent":b["published_false_positive_pct"],
 "exact_special_false_positive_26_of_61_pct":pct(false_lesions,L),
 "neoplasm_denominator_61_numerators_rounding_to_printed_rate_1dp":
     targets(b["published_false_positive_pct"],L,1),
 "all_malignant_lesions_per_investigated_lesions_pct":pct(ML,F),
 "new_localized_lesions_per_investigated_lesions_pct":pct(V,F),
 "patient_age_bins_reported_vs_sex_subtotals":sex_strata,
 "sex_subtotals_female_male":sx,
 "published_sex_totals_female_male":b["published_total_female_male"]
}
j=a["jp"]
jp={
 "investigable_pct_using_guideline_total":pct(j["investigation_n"],j["printed_baseline_n"]),
 "investigable_pct_using_original_total":pct(j["investigation_n"],N),
 "required_denominator_range_for_printed_investigable_pct_and_n":
    [n for n in range(j["investigation_n"],2*N+1)
     if (Decimal(100*j["investigation_n"])/n).quantize(Decimal("0.1"),rounding=ROUND_HALF_UP)
        ==Decimal(str(j["printed_exam_positive_pct"]))],
 "sum_of_guideline_no_abnormality_benign_other_malignant_and_localized_if_people":
    j["printed_no_neoplasm_n"]+j["printed_benign_n"]+j["printed_other_malignant_n"]+j["detected_localized_people"],
 "percent_using_printed_benign_n_and_investigation_n":pct(j["printed_benign_n"],j["investigation_n"]),
 "numerator_that_matches_printed_benign_percent_if_173_people":targets(j["printed_benign_pct"],A,1),
 "crude_localized_detection_pct_using_guideline_total":pct(U,j["printed_baseline_n"]),
 "proportion_suspects_with_target_ppv_pct":pct(U,A)
}
m=a["mai"]
mai={
 "initial_comprehensive_detected_pct":pct(m["cancer_detected_comprehensive"],m["baseline_total"]),
 "wb_mri_alone_detected_pct":pct(m["wb_mri_alone_detected"],m["baseline_total"]),
 "wb_mri_alone_plus_one_also_seen_on_dedicated_brain_mri_pct":
     pct(m["wb_mri_alone_detected"]+m["also_visible_on_wb_mri_among_dedicated_brain_detections"],
         m["baseline_total"]),
 "comprehensive_false_positive_among_without_diagnosed_cancer_pct":
     pct(m["comprehensive_false_positive_individuals"],m["reference_without_diagnosed_cancer"]),
 "wb_mri_false_positive_among_without_diagnosed_cancer_pct":
     pct(m["wb_mri_false_positive_individuals"],m["reference_without_diagnosed_cancer"]),
 "additional_evaluation_pct":pct(m["additional_evaluation"],m["baseline_total"])
}
v=a["villani16"]; w=a["villani11"]
villani={
 "early_2011_initial_group_assignment":[w["underwent_surveillance"],w["identified"]-w["underwent_surveillance"]],
 "updated_2016_initial_group_assignment":[v["opted_for_surveillance"],v["declined_initially"]],
 "known_crossover_count":v["crossed_to_surveillance"],
 "recomputed_ever_surveillance":v["opted_for_surveillance"]+v["crossed_to_surveillance"],
 "recomputed_never_surveillance_by_exposure_counts":v["declined_initially"]-v["crossed_to_surveillance"],
 "excess_if_ever_surveillance_plus_initial_declines_are_summed_as_disjoint_people":
    v["ever_surveillance"]+v["declined_initially"]-v["identified"],
 "percent_under_surveillance_with_asymptomatic_tumor":pct(v["asymptomatic_people"],v["ever_surveillance"]),
 "percent_among_initial_declines_with_symptomatic_tumor":pct(v["symptomatic_people"],v["declined_initially"]),
 "crude_alive_among_known_tumor_cases_pct":
   [pct(v["alive_in_surveillance_cancer_subgroup"],v["asymptomatic_people"]),
    pct(v["alive_in_symptomatic_cancer_subgroup"],v["symptomatic_people"])],
 "separate_published_five_year_survival_pct":v["survival_pct"],
 "published_five_year_point_difference_pct":q(v["survival_pct"][0]-v["survival_pct"][1])
}
t=a["signified"]
later={
 "baseline_scan_detection_pct":pct(t["first_scan_cancers"],t["first_screen_n"]),
 "second_scan_detection_pct":pct(t["second_scan_cancers"],t["second_screen_n"]),
 "new_cancers_after_both_scans_as_count":t["screen_detected_neoplasms"],
 "people_detected_by_either_scan_pct_of_baseline_cohort":pct(t["screen_detected_individuals"],t["first_screen_n"]),
 "early_neoplasms_pct_of_detected_neoplasms":pct(t["early_stage_neoplasms"],t["screen_detected_neoplasms"]),
 "after_baseline_investigations_pct":pct(t["investigation_after_first_n"],t["first_screen_n"]),
 "after_second_scan_investigations_pct":pct(t["investigation_after_second_n"],t["second_screen_n"])
}
trace={
 "purported_trial_size_equals_pasoglou_reference_number":
      l["purported_pasoglou_trial_size"]==p["citation_superscript"],
 "pasoglou_repeated_weighted_pct_equals_original_meta":
      p["reported_summary_detection_pct"]==b["published_weighted_new_localized_detection_pct"],
 "count_that_would_yield_chinese_percentage_if_literal_hypothetical_70":
      liu_candidate,
 "contrasting_binomial_ci_for_hypothetical_70_reproduction_only":
     [cp95(k,l["purported_pasoglou_trial_size"]) for k in liu_candidate],
 "published_actual_weighted_META_interval_pct":b["published_weighted_interval_pct"],
 "chinese_sensitivity_and_specificity_bands_match_zugni_predisposition_intro":
     l["reported_sensitivity_range_pct"]==a["zugni"]["predisposition_sensitivity_pct"]
     and l["reported_specificity_range_pct"]==a["zugni"]["predisposition_specificity_pct"],
 "consul_173_matches_investigation_only":a["consul"]["printed_ballinger_group_people"]==A,
 "ballinger_target_per_investigation_individual_pct":pct(U,A)
}
print(json.dumps({"liu_citation_trace":trace,"ballinger":ballinger,"japanese_guideline":jp,
                  "mai_cancer_screening":mai,"villani":villani,"signified":later},
                 sort_keys=True,ensure_ascii=False,indent=2))
