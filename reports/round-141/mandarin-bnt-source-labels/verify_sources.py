#!/usr/bin/env python3
"""Checks correspondence between recorded reading controls and frozen inputs, offline."""
import json
from pathlib import Path

def local(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))

src=local("sources.json")
x=local("inputs.json")
r=src["dual_read_controls"]
b=x["bnt_c_2022"]
g=x["guo_2006_public_abstract"]
c=x["composite_2023"]
q=x["irt_2025"]
i=[13,18,24,26,28]
ref={k:hk for k,tw,hk in x["chen_2014"]["common_t2_item_taiwan_hongkong"]}
checks={
 "frontiers_PDF_vs_HTML_Table_1":r["bj_frontiers_print_table1"]==[b["public_counts"][k] for k in ["total","low","high"]],
 "frontiers_PDF_vs_HTML_Table_2":r["bj_frontiers_print_table2_hk_and_tw_n"]==[b["public_counts"][k] for k in ["hk","tw"]],
 "frontiers_PDF_vs_HTML_Table_4":r["bj_frontiers_print_table4_first_nonconstant"]==b["table4_low_high_chi_p"][4],
 "cheung_p51_same_labels":r["hk_print_51_5_label_vector"]==[x["cheung_2004"]["table4_source_hk_in_30_item_order"][k-1] for k in i],
 "karger_printed_HK_rows":r["karger_print_5_label_vector"]==[ref[k] for k in i],
 "CNKI_and_Guo_author_retelling":r["cnki_abstract_2006_and_guo_2014_self_review_cut_and_rates"]==[g["positive_threshold"],*[u[2] for u in g["case_groups"]],g["controls"][1]],
 "Chinese_guideline_section_1_2_2":r["yiigle_guide_cut_ad_mci"]==[g["guide_positive_threshold"],*g["guide_pairs"][1][1:],*g["guide_pairs"][0][1:]],
 "Sage_composite_abstract":r["sage_published_abstract_comp_2023_nonsemantic_pca_and_combinedAUC"]==[c["rows"][2][2],c["rows"][3][2],c["pca_non_sv_roc"]["abstract_composite_pct"]],
 "composite_author_paginated_copy":r["author_paginated_body_comp_2023_nonsemantic_pca_and_combinedAUC"]==[c["rows"][2][1],c["rows"][3][1],c["pca_non_sv_roc"]["table_composite_pct"]],
 "IRT_published_abstract_factor_count":sum(r["sage_irt_abstract_n_and_factor_counts"][1:])==q["n_items"] and r["sage_irt_abstract_n_and_factor_counts"][0]==q["n"]
}
assert all(checks.values())
assert len({a["id"] for a in src["sources"]})==len(src["sources"])
assert all(s["landing"].startswith("https://") and s["locator"] and s["doi"] for s in src["sources"])
print(json.dumps({"check_scope":"Recorded independent/public reading controls vs numeric transcription; no network and no claims of live accessibility.",
                  "checked_utc":src["checked_utc"],"controls":checks,"sources":len(src["sources"]),
                  "targeted_repository_items":src["prior_repository"]["targeted_prior_reports_sources_and_overviews_read"]},ensure_ascii=False,sort_keys=True,indent=2))
