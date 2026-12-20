#!/usr/bin/env python3
"""Audit published aggregate trial labels, denominators, and arithmetic."""
import json
from pathlib import Path

def rate(n,d):
    return n/d

def by_arms(events,sets):
    assert len(events)==len(sets) and all(0<=a<=b for a,b in zip(events,sets))
    return [rate(a,b) for a,b in zip(events,sets)]

def display_pct(x,d=1):
    return [round(100*y,d) for y in x]

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    a,t,b,g,j=(d[k] for k in ("avaglio","rtog0825","postmarketing_japan","arte","china_2025_ajcr"))
    rt=t["final_journal"]; meet=t["first_meeting"]
    assert sum(t["final_randomized"])==637 and t["final_primary_analysis"]<637<t["enrolled_before_randomized"]
    assert sum(a["randomized"])==921 and sum(a["safety_as_treated"])==911
    a_all=by_arms(a["subsequent_bevacizumab"],a["randomized"])
    a_cond=by_arms(a["subsequent_bevacizumab"],a["subsequent_any_registered_by_arm"])
    t_all=by_arms(rt["assigned_or_continued_bev"],t["final_randomized"])
    t_cond=by_arms(rt["assigned_or_continued_bev"],rt["treatment_revealed"])
    t_early_cond=by_arms(meet["assigned_or_continued_bev_by_arm"],meet["revealed_by_arm"])
    assert display_pct(a_cond)[1]==a["subsequent_placebo_reported_conditional_pct"]
    assert display_pct(a_cond,0)[1]==display_pct(t_cond,0)[1]==j["crossover_pct"]
    assert display_pct(a_all,0)[1]!=j["crossover_pct"] and display_pct(t_all,0)[1]!=j["crossover_pct"]
    a_all_safety=by_arms(a["grade3_any"],a["safety_as_treated"])
    a_related=by_arms(a["grade3_assigned_drug_related"],a["safety_as_treated"])
    assert display_pct(a_all_safety)==a["safety_published_pct_all"]
    assert display_pct(a_related)==a["safety_published_pct_related"]
    b_rate=rate(b["grade_ge3_related_persons"],b["safety_population"])
    assert round(100*b_rate,1)==b["printed_percent"]==j["japan_grade3"]
    assert sum(b["stage_new_recurrent_malignant_glioma"])==b["safety_population"]
    assert b["grade_ge3_related_events"]>b["grade_ge3_related_persons"]
    assert rt["reported_P_OS_PFS"][1]>rt["prespecified_two_sided_levels_OS_PFS"][1]
    assert meet["reported_P_OS_PFS"][1]>meet["stated_levels_OS_PFS"][1]
    details=[
        g["author_manuscript_table1_mgmt_methylated"],
        g["author_manuscript_table1_mgmt_unmethylated"],
        g["author_manuscript_table1_mgmt_no_data"]
    ]
    assert [sum(x) for x in zip(*details)]==g["randomized"]
    g_known=sum(details[0])+sum(details[1])
    assert g_known==71 and sum(details[0])==16 and sum(details[1])==g["results_MGMT_available_unmethylated"][1]==55
    assert g_known!=g["results_MGMT_available_unmethylated"][0]==72
    assert j["ARTE_Table6_PFS"] not in [g["PFS_ITT"],g["PFS_central_review"],g["PFS_PP_mgmt_unmethylated_and_centrally_confirmed"]]
    out={
     "pin":d["fixed_commit"],
     "crossover":{
       "arm_order":["bevacizumab","placebo"],
       "AVAglio_primary_placebo":[a["subsequent_bevacizumab"][1],a["randomized"][1]],
       "AVAglio_subsequent_any_anticancer_placebo":[a["subsequent_bevacizumab"][1],a["subsequent_any_registered_by_arm"][1]],
       "AVAglio_all_pct":display_pct(a_all,4),
       "AVAglio_subsequent_anticancer_pct":display_pct(a_cond,4),
       "RTOG_final_placebo_randomized":[rt["assigned_or_continued_bev"][1],t["final_randomized"][1]],
       "RTOG_final_placebo_revealed":[rt["assigned_or_continued_bev"][1],rt["treatment_revealed"][1]],
       "RTOG_final_all_pct":display_pct(t_all,4),
       "RTOG_final_revealed_pct":display_pct(t_cond,4),
       "RTOG_first_meeting_revealed_pct":display_pct(t_early_cond,4)
     },
     "safety":{
       "AVAglio_as_treated":a["safety_as_treated"],
       "AVAglio_all_cause_at_least_grade3_pct":display_pct(a_all_safety,4),
       "AVAglio_assigned_drug_related_at_least_grade3_pct":display_pct(a_related,4),
       "Japan_ADR_persons_total_events":[b["grade_ge3_related_persons"],b["safety_population"],b["grade_ge3_related_events"]],
       "Japan_ADR_pct":round(100*b_rate,5),
       "Japan_newly_diagnosed_or_recurrent_malignant_glioma":b["stage_new_recurrent_malignant_glioma"]
     },
     "RTOG_versions":{
       "meeting_nominal_p_OS_PFS":meet["reported_P_OS_PFS"],
       "meeting_stated_thresholds_OS_PFS":meet["stated_levels_OS_PFS"],
       "journal_nominal_p_OS_PFS":rt["reported_P_OS_PFS"],
       "journal_prespecified_two_sided_thresholds_OS_PFS":rt["prespecified_two_sided_levels_OS_PFS"],
       "journal_PFS_P_over_threshold":rt["reported_P_OS_PFS"][1]/rt["prespecified_two_sided_levels_OS_PFS"][1]
     },
     "ARTE":{
       "per_arm_genotype_table_known_unmethylated":details[1],
       "per_arm_genotype_table_known_methylated":details[0],
       "per_arm_genotype_table_missing":details[2],
       "available_table_vs_results":[g_known,g["results_MGMT_available_unmethylated"][0]],
       "methylated_count_minimum":sum(details[0]),
       "pct_unmethylated_if_body_or_table_denominator":display_pct([55/72,55/71],3),
       "Chinese_review_Table6_PFS_vs_original_ITT": [j["ARTE_Table6_PFS"],g["PFS_ITT"]],
       "alternate_source_values_central_and_PP":[g["PFS_central_review"],g["PFS_PP_mgmt_unmethylated_and_centrally_confirmed"]],
       "ITT_central_PP_P_values":[g["PFS_ITT_p"],g["PFS_central_p"],g["PFS_PP_p"]]
     },
     "context":{
        "AVAglio_qol_endpoint_event_sets":a["qol_endpoint_definitions"]
     }}
    print(json.dumps(out,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
