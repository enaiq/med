"""Three penile cancer articles: pure aggregate checks, no network or individual data."""
from fractions import Fraction
import math
import json

def pair_survival_upper(r,s):
    return Fraction(r-s,r) if 0<=s<=r else Fraction(0)

def upper_km(n,events,observations_le_median):
    remain=n-observations_le_median
    vals=[(pair_survival_upper(n,k)*pair_survival_upper(remain,events-k),k)
          for k in range(events)]
    return max(vals)

tumors={
    "T_stage":((82,15),(24,17)),
    "histologic_grade":((33,4),(73,28)),
    "depth":((18,0),(98,32)),
    "lymphovascular":((31,23),(75,9)),
    "cavernosal_1":((73,21),(33,11)),
    "cavernosal_2":((51,29),(55,3)),
    "urethral":((24,17),(82,15)),
    "node":((24,21),(82,11)),
}
xie={"n_initial":106,"followed":101,"death_all":39,"death_cancer":32,
     "five_year_css_print_pct":68.3,"follow_up_median_print_months":53,
     "cancer_death_time_range_print_months":[8,60],
     "simple_cancer_death_complement_pct":100*69/101,
     "followup_proportion_pct":100*101/106,
     "grade_middle_count_result":46,"grade_middle_count_discussion":47,
     "grade_middle_pct_result_n106":100*46/106,"grade_middle_pct_discussion_n106":100*47/106,
     "printed_lymphovascular_P_table":.006,"printed_lymphovascular_P_discussion":.005,
     "table1_totals":{k:[sum(v[0] for v in z),sum(v[1] for v in z)] for k,z in tumors.items()}}
assert xie["table1_totals"]["depth"]==[116,32]
assert all(s==32 for n,s in xie["table1_totals"].values())
assert all(n==106 for k,(n,s) in xie["table1_totals"].items() if k!="depth")
kmax,k=upper_km(101,32,51)
xie["conditional_KM_bound"]={"early_observation_lower":51,
                            "risk_remaining_upper":50,
                            "maximizing_early_event_count":k,
                            "upper_fraction":str(kmax),
                            "upper_percent":100*float(kmax),
                            "printed_rounded_lower_percentage":68.25,
                            "gap_to_print_lower_percentage_points":68.25-100*float(kmax)}
assert k==31 and kmax==Fraction(343,505)
assert xie["conditional_KM_bound"]["gap_to_print_lower_percentage_points"]>0

prob=[i/10 for i in range(1,9)]
points_3=[218,190,169,148,128,102,78,41]
points_5=[191,164,142,121,100,78,50,28]
gaps=[a-b for a,b in zip(points_3,points_5)]
ranges=[[g-1,g+1] for g in gaps]
gao={
    "nomogram_p":prob,"nomogram_score_3y":points_3,"nomogram_score_5y":points_5,
    "score_offsets":gaps,"common_affine_Cox_offset_rounding_ranges":ranges,
    "common_offset_intersection_lower":max(a for a,b in ranges),
    "common_offset_intersection_upper":min(b for a,b in ranges),
    "gap_in_0_1_and_0_8_ranges":ranges[0][0]-ranges[-1][1],
    "validation_histology_counts":[144,5,7,0,0],
    "validation_SCC_and_all_other_pct":[100*144/156,100*12/156],
    "validation_sourced_other_percent_cells":[92.3,7.7],
    "validation_zero_group_simple_pct":[0,0],
    "training_married_unknown_count":[306,18],
    "training_married_unknown_count_pct":[100*306/528,100*18/528],
    "training_married_unknown_print_pct":[60.0,1.4],
    "ELN_table_split":13,"ELN_lower_group_text_max_in_survival_paragraph":39,
    "SEER_development_n":528,"Anhui_external_n":156
}
assert gao["gap_in_0_1_and_0_8_ranges"]==12
assert sum(gao["validation_histology_counts"])==156
assert [round(p,1) for p in gao["validation_SCC_and_all_other_pct"]]==gao["validation_sourced_other_percent_cells"]

bu_original=[("clinical_N",2.266,.965,5.320,.060),("grade",1.808,.795,4.111,.158),
             ("PL",3.295,1.411,7.695,.006),("FIB",2.270,1.004,5.131,.049),
             ("NLR",1.423,.550,3.682,.467),("LMR",.472,.179,1.246,.130)]
bu={"n":142,"clinical_nonzero_n":18+27+14,"pathologic_PL_positive":32,"checks":{}}
for name,hr,l,u,p in bu_original:
    z=math.log(hr)/(math.log(u/l)/3.92)
    bu["checks"][name]={"published_HR_CI_P":[hr,l,u,p],
                        "geometric_center":math.sqrt(l*u),
                        "P_from_width_and_HR":math.erfc(abs(z)/math.sqrt(2))}
print(json.dumps({"xie":xie,"gao":gao,"bu":bu},ensure_ascii=False,indent=2))
