#!/usr/bin/env python3
"""Recompute publicly reported aggregate consistency checks offline."""
from pathlib import Path
from math import sqrt
import json
P=Path(__file__).resolve().parent
D=json.loads((P/"source-values.json").read_text(encoding="utf8"))
t=D["tailorx_main"]; c=D["chinese_statements"]; r=D["rxponder"]
rd=lambda x: round(x,6)
def shifts(a,b):
    # Positive offset means the left-hand source row is later than its matching current row.
    rows=[]
    for lag in range(-len(a)+1,len(a)):
        p=[(i,i-lag) for i in range(len(a)) if 0<=i-lag<len(b)]
        rows.append([lag,len(p),sum(a[i]==b[j] for i,j in p)])
    return rows
def arm_totals(block):
    return [sum(block[i][0] for i in range(k,len(block),2)) for k in (0,1)]

assert t["registered"]>=t["eligible"]>t["eligible_with_followup"]
assert sum(t["risk_groups"])==t["eligible_with_followup"]==9719
assert sum(t["randomized_arms_in_ET_CET_order"])==t["risk_groups"][1]==c["jebm_2019"]["randomized"]
frac0=100*c["jebm_2019"]["randomized"]/c["jebm_2019"]["stated_eligible"]
frac1=100*c["jebm_2019"]["randomized"]/t["eligible_with_followup"]
assert round(frac0)!=69 and round(frac1)==69==c["jebm_2019"]["published_percent"]
assert c["jebm_2019"]["published_distant_recurrence_percent"]==t["distant_free_9_year_percent"]==c["cma_2025"]["labeled_postmenopausal_9yr_distant_free"]
mixed=[p+q for p,q in zip(t["randomized_premenopausal_ET_CET"],t["randomized_postmenopausal_ET_CET"])]
assert mixed==t["randomized_arms_in_ET_CET_order"]
expect=t["idfs_age_by_score_cells_interaction"]
assert expect["p"]==c["jebm_2019"]["published_distant_p_at_age_at_most_50_RS16_to_25"]!=t["distant_age_interaction_p"]
sub={k:{"from_9yr_point_diff":rd(b[0]-a[0]),"simple_independent_arm_SE_pp":rd(sqrt(a[1]**2+b[1]**2))}
     for k,(a,b) in t["age_at_most_50_exploratory_table3_distant_free_9yr_se"].items()}
assert [x["from_9yr_point_diff"] for x in sub.values()]==c["jebm_2019"]["published_subgroup_percent_point_benefit_summary"]
score_lo,score_hi=c["cma_2023"]["score_bounds_text_middle"]
def native_label(i):
    if i<score_lo: return "low"
    if score_lo<=i<score_hi: return "middle"
    if i>=c["cma_2023"]["high_lower"]: return "high"
    return None
gaps=[i for i in range(101) if native_label(i) is None]
assert gaps==[25] and c["cma_2023"]["recommendation_range_middle"]==[11,25]
assert c["cma_2023"]["ibcs_registered_n"]==t["registered"]
assert r["planned"]["assayed_or_screened_approx"]==c["cma_2023"]["rx_planned_RS_at_most_25_label"]
assert sum(r["planned"]["NCTN_and_UNICANCER_targets"])==r["planned"]["randomization_target"]==5000
assert r["randomized"]-r["post_randomization_ineligible"]==r["analysis_n"]==c["cma_2023"]["rx_analyzed_n"]
assert sum(r["menopausal_analysis_n_pre_post"])==r["analysis_n"]==sum(r["randomized_analysis_arms_ET_CET"])
assert c["cma_2023"]["pre_idfs_5yr_et_cet"]==r["five_year_idfs_pre_ET_CET"]
assert c["cma_2023"]["post_idfs_5yr_et_cet"]==r["five_year_idfs_post_ET_CET"]

early=r["table2_early_all_blocks"]; curr=r["table2_current_all_blocks"]
early_y=[x[1:] for x in early["post"]]; curr_y=[x[1:] for x in curr["post"]]
offset=shifts(early_y,curr_y)
assert [x for x in offset if x[0] in (-1,0,1)]==[[-1,7,0],[0,8,2],[1,7,7]]
assert sum(a[0]!=b[0] for a,b in zip(early["post"],curr["post"]))==len(r["table2_row_labels"])==8
ctr=[k for k in sorted(early) if k!="post"]
assert sum(sum(a==b for a,b in zip(early[k],curr[k])) for k in ctr)==24
assert arm_totals(early["post"])==[1864,1667] and arm_totals(curr["post"])==[1671,1657]
pre=r["five_year_idfs_pre_ET_CET"]
assert r["discussion_described_as_relative_increase_in_survival_percent"]==[rd(100*(1-r["pre_idfs_hr_ci95"][0])),rd(100*(1-r["pre_drfs_hr_ci95"][0]))]
assert rd(pre[1]-pre[0])==4.9
assert t["tailorx_asian_analysis"]["asian_RS11_25"]<t["tailorx_asian_analysis"]["asian_all"]
out={
 "checks_pass":True,
 "tailorx":{"eligible_total_from_score_rows":sum(t["risk_groups"]),
           "chinese_vs_original_randomized_percentage":[rd(frac0),rd(frac1)],
           "as_rounded": [round(frac0),round(frac1)],
           "randomized_total":sum(mixed),
           "total_premenopausal_and_postmenopausal":[sum(t["randomized_premenopausal_ET_CET"]),sum(t["randomized_postmenopausal_ET_CET"])],
           "published_freedom_from_distant_recurrence_9yr":t["distant_free_9_year_percent"],
           "simple_complement_9yr":[rd(100-x) for x in t["distant_free_9_year_percent"]],
           "published_idfs_age_by_RS_interaction_number_of_cells":expect["age_categories"]*expect["rs_categories"],
           "idfs_age_RS_interaction_p":expect["p"],"distant_age_interaction_p":t["distant_age_interaction_p"],
           "exploratory_table3_controls":sub,
           "remaining_margin_in_published_primary_HR_upper":rd(t["noninferiority_hr_margin"]-t["randomized_idfs_hr_ci95"][2]),
           "missing_integer_under_chinese_body_thresholds":gaps},
 "rxponder":{"planned_groups":r["planned"],"actual_named_denominators":[r["randomized"],r["analysis_n"]],
            "overall_and_interaction_p_values":r["p"],
            "early_post_n":arm_totals(early["post"]),"current_post_n":arm_totals(curr["post"]),
            "post_in_table1_n":r["strata_table1_n"]["post"],
            "post_prorated_cells_full_scan_lag_n_matches":offset,
            "unchanged_adjacent_triples":{k:sum(a==b for a,b in zip(early[k],curr[k])) for k in ctr},
            "published_effect_label_vs_scale":{"failure_relative_hazard_red_percent":r["discussion_described_as_relative_increase_in_survival_percent"],
              "pre_iDFS_5yr_absolute_percentage_points":rd(pre[1]-pre[0]),
              "pre_iDFS_5yr_relative_benefit_percent":rd(100*(pre[1]-pre[0])/pre[0]),
              "pre_iDFS_complement_5yr_relative_risk_decrease_percent":rd(100*(pre[1]-pre[0])/(100-pre[0])),
              "pre_DRFS_5yr_absolute_pp_and_CI":r["pre_drfs_5yr_absolute_difference_percentage_points_ci"]}},
}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
