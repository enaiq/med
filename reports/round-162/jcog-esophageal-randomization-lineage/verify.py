#!/usr/bin/env python3
"""Recalculate reported arm mapping and one-decimal denominators in published aggregates."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

def pct(k,n,digits=1):
    return str((Decimal(k)*100/Decimal(n)).quantize(
        Decimal(1).scaleb(-digits),rounding=ROUND_HALF_UP))

def choices(k, shown, maximum):
    return [n for n in range(k,maximum+1) if pct(k,n)==shown]

def reverse_hr(hr_ci):
    h,lo,hi=map(lambda n:Decimal(str(n)),hr_ci)
    return [str((1/x).quantize(Decimal(".000001"))) for x in [h,hi,lo]]

def main():
    src=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    j9=src["jcog9907"]; j1=src["j1109"]
    assert j9["actual_drugs_by_arm"] == j9["table_drug_by_row"] == ["CF","CF"]
    assert j9["same_referenced_cn_body_drugs"]=="DCF"
    original={arm:{"PFS_5y":p,"OS_5y":s} for arm,p,s in zip(j9["outcomes_in_report_order"],j9["original_PFS_5y"],j9["original_OS_5y"])}
    table={arm:{"PFS_5y":p,"OS_5y":s} for arm,p,s in zip(j9["table_rows_order"],j9["table_PFS_5y"],j9["table_OS_5y"])}
    arm_exchanged={k:original[v] for k,v in zip(j9["table_rows_order"],j9["outcomes_in_report_order"])}
    fields=["PFS_5y","OS_5y"]
    matches_same=sum(original[arm][field]==table[arm][field] for arm in table for field in fields)
    matches_swapped=sum(arm_exchanged[arm][field]==table[arm][field] for arm in table for field in fields)
    assert matches_same==0 and matches_swapped==4
    assert j9["original_interim_PFS_p"]>j9["protocol_PFS_stopping_boundary"]
    assert j9["table_PFS_p"]==j9["full_PFS_p"] and j9["table_OS_p"]==j9["full_OS_p"]

    a=j1["asco"]; p=j1["population"]; cs=j1["csr_primary"]; f=j1["csr_final"]
    for words_true,words_printed in zip(j1["actual_primary_treatment_contrasts"],j1["asco_printed_HR_phrase_order"]):
        assert words_true[::-1]==words_printed
    assert a["OS_HR_ORIENTED_VALUES"]==cs["OS_HR"] and a["OS_3y"]==cs["OS_3y"]==j1["formal_article_abstract"]["OS_3y"]
    assert cs["OS_primary_DCF_one_sided_p"]<cs["multiplicity_boundary"]

    r0={name:[pct(k,n) for k,n in zip(a["R0_counts"],ns)] for name,ns in p.items()}
    pcr={name:[pct(k,n) for k,n in zip(a["pcr_counts"],ns)] for name,ns in p.items()}
    early_pcr_choices=[choices(k,v,n) for k,v,n in zip(a["pcr_counts"],a["pcr_pct"],p["randomized"])]
    late_cf_preserving_four=choices(4,"2.2",199)
    late_dcf_preserving_forty=choices(40,"18.6",202)
    late_dcf_needed_n=choices(40,"18.6",500)
    life_j1=j1["chinese_life_science2024"]; cc=j1["cancer_communications2025"]
    assert r0["randomized"]==a["R0_pct"]==cc["table_R0_pct"]==j1["chinese_jdigest2022_R0_pct"]
    assert a["pcr_pct"]==cc["table_pcr_pct"]==j1["chinese_jdigest2022_pcr_pct"]
    assert pcr["randomized"]==["2.0","19.8","38.5"] and pcr["safety"]==["2.1","20.4","40.3"]
    assert early_pcr_choices==[list(range(187,196)),[202],[200]]
    assert late_dcf_preserving_forty==[] and late_dcf_needed_n==[215]
    assert life_j1["OS_3y"]==a["OS_3y"][:2] and life_j1["PFS_3y"]==a["PFS_3y"][:2]
    assert life_j1["pcr_pct"]==cc["paragraph_pcr_pct"][:2]!=a["pcr_pct"][:2]
    assert cc["paragraph_pcr_pct"]==j1["JTD2026"]["pcr_pct"]
    assert a["median_OS_years"]!=cc["table_median_OS_years"]

    print(json.dumps({
      "JCOG9204_distinct_design":src["jcog9204"],
      "JCOG9907":{"primary_post_pre_n":j9["phase3_n"],"source_5y":original,"derivative_5y_as_printed":table,
      "same_arm_matches":matches_same,"opposite_arm_matches":matches_swapped,"slots":4,
      "preoperative_minus_postoperative_pp":{key:original["preoperative"][key]-original["postoperative"][key] for key in fields},
      "interim_primary_PFS_p_and_boundary":[j9["original_interim_PFS_p"],j9["protocol_PFS_stopping_boundary"]]},
      "JCOG1109":{"original_primary_OS_HR_and_CI":cs["OS_HR"],"reciprocals_under_reversed_comparison":[reverse_hr(x) for x in cs["OS_HR"]],
      "final_followup_OS_HR_and_CI":f["OS_HR"],"primary_multiplicity_comparison":[cs["OS_primary_DCF_one_sided_p"],cs["multiplicity_boundary"]],
      "earlier_six_pathology_RECALCULATIONS_by_candidate_sets":{"R0":r0,"pCR":pcr},
      "earlier_pCR_compatible_denominators_in_arm_bounds":early_pcr_choices,
      "2024_published_pair_if_earlier_pCR_counts_are_held_fixed":{"CF_n_possible":late_cf_preserving_four,"DCF_n_possible_in_arm":late_dcf_preserving_forty,"DCF_n_outside_arm_needed":late_dcf_needed_n},
      "2025_table_and_text_pCR":{"2022_ASCO_match":cc["table_pcr_pct"],"within_article_text":cc["paragraph_pcr_pct"]},
      "2025_edition_fingerprints":{"early_ASCO_3yr_OS":a["OS_3y"],"early_ASCO_median_OS":a["median_OS_years"],
      "Cancer_Commun_table_median_OS":cc["table_median_OS_years"]}},
      "Faron_histology_context":src["faron"]
    },ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
