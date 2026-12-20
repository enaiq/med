#!/usr/bin/env python3
"""Reconcile independent public aggregate/source cards. No network."""
import json
from pathlib import Path

def load(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))

v=load("inputs.json")
keys=load("sources.json")["independent_cards"]
c=v["cai"]
h=v["hammers"]
d=v["domestic"]
p=keys["frontiers_page5"]
t=c["table1"]
merge_check=[
    [e[0] for e in t["age"]],
    [e[1] for e in t["age"]],
    [e[0] for e in t["ed"]],
    [e[1] for e in t["ed"]],
    t["men"],
    t["women"],
    [t["printed"][0][0],t["printed"][1][0],t["printed"][0][1],t["printed"][1][1],t["printed"][2][1]],
]
check={
 "Frontiers_printed_Table1_all_six_forms":merge_check==[p["age_means"],p["age_SD"],p["education_means"],p["education_SD"],p["male"],p["female"],p["F_age_education_P_age_education_gender"]],
 "Frontiers_PMC_archive_Table9_BVMT_all_six_forms":c["table9"]["BVMT"]==keys["pub_archive_bvmt_rows_raw"],
 "Frontiers_printed_Table9_HVLT_Form1_Trial_And_Total":[e[0] for e in c["table9"]["HVLT"][0][:4]]==keys["frontiers_page9_HVLT_form1_study_and_total"],
 "OUP_Articles_Methods_And_Diagnostic_Composition":[h["diagnostic_final_NC_MCI_AD"],h["methods_ROC_impaired_intact"]]==keys["OUP_diagnostic_and_combined_method"],
 "OUP_Table7_Points_All_Six_Measures":h["table7_Se_Sp_LR_Se_Sp_RLS"]==keys["OUP_table7_by_metric"],
 "OUP_Table8_Four_Cells_And_Print_Rates":[h["table8_RBANS_fixed_cut_LR"],h["table8_TP_FP_FN_TN"],h["table8_Se_Sp_PPV_NPV_acc"]]==keys["OUP_table8_cut_counts_print"],
 "OUP_Tables4_5_6_BVMT_AUCs":h["bvmt_table4_5_6_auc_LR_RLS_total"]==keys["OUP_BVMT_AUC_Tab4_5_6"],
 "Formal_Chinese_Citation_and_MCCB_Norm_Context":[d["chin_j_neurol_2024_hammers_bibliographic_ref"],d["rehabilitation_medicine_2025_print_hammers_bibliographic_ref"],d["natl_med_j_china_2025_bvmt_recommendation"],d["shi_2015_mccb_norm_n"],d["shi_2015_mccb_retest_n"],d["shi_2015_community_age_range"]]==keys["domestic_reference_keys"]
}
assert all(check.values()), check
print(json.dumps({"mode":"offline comparison of independent public aggregate transcriptions; article citations and exact placements in sources.json","checks":check},ensure_ascii=False,indent=2,sort_keys=True))
