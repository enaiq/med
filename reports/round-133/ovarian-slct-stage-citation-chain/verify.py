#!/usr/bin/env python3
"""Offline replication of published SLCT cohort and citation aggregates."""
from fractions import Fraction as F
from math import comb
import json


def c(n,k):
    return comb(n,k) if 0 <= k <= n else 0


def rfpc(a,b,digits=8):
    return round(float(F(100*a,b)),digits)


def nearest_percent(a,b,digits):
    s=10**digits
    return float(F(int(F(100*a*s,b)+F(1,2)),s))


def q(a,b,c0,d):
    """Two-sided Fisher, probability ordering, exact integer weights."""
    n1,n2,m = a+b,c0+d,a+c0
    weights=[c(n1,x)*c(n2,m-x) for x in range(max(0,m-n2),min(m,n1)+1)]
    obs=c(n1,a)*c(n2,c0)
    den=c(n1+n2,m)
    assert sum(weights)==den
    return F(sum(w for w in weights if w<=obs),den)


def display_p(p):
    return round(float(p),10)


def rate_set(table):
    return {"fss_percent":rfpc(table[0],table[1]),"radical_percent":rfpc(table[2],table[3]),
            "whole_percent":rfpc(table[0]+table[2],table[1]+table[3]),
            "fss_minus_radical_percentage_points":
                round(float(100*(F(table[0],table[1])-F(table[2],table[3]))),8)}


def main():
    # Position of Gui's recurrence cell is a publication label, not a case linkage.
    ia_t4 = [21,273,6,121]
    ia_2021 = [21,265,6,97]
    fss_denoms = [23,5,47,4,117,19,4,None,7,5,24,8,3,7]
    radical_denoms = [9,None,14,None,44,9,13,None,None,9,None,15,None,8]
    ia_fss_events = [1,4,2,1,5,2,4,None,0,0,3,0,0,1]
    ia_radical_events = [0,None,0,None,5,None,0,None,None,0,None,0,None,1]
    num_sum = lambda seq: sum(value for value in seq if value is not None)
    assert num_sum(fss_denoms)==273 and num_sum(radical_denoms)==121
    assert num_sum(ia_fss_events)==23 and num_sum(ia_radical_events)==6
    assert num_sum(ia_fss_events)-2==ia_t4[0]
    assert ia_t4[1]+ia_t4[3]==394 and ia_t4[0]+ia_t4[2]==27
    assert ia_2021[1]+ia_2021[3]==362
    assert [nearest_percent(21,273,0),nearest_percent(6,121,0)]==[8,5]
    assert [nearest_percent(21,265,0),nearest_percent(6,97,0)]==[8,6]
    # Aggregate by column only; one-person stage groups are not reproduced.
    local_n=23
    local_table2_sum={"chemotherapy_no_yes":[17,6],"recurrence_no_yes":[15,8],"status_dfs_awd_dod":[16,3,4]}
    local_table2_printed={"chemotherapy_no_yes":[18,5],"recurrence_no_yes":[16,7],"status_dfs_awd_dod":[16,3,4]}
    assert all(sum(x)==local_n for d in (local_table2_sum,local_table2_printed) for x in d.values())
    rec_ia=[2,15]
    area_death_counts=[1,2]
    assert rec_ia[0]==2 and sum([7,8])==15
    # Exact test rounding controls use only published baseline and event margins.
    all_fisher = [{"treated_recurrence": a, "total_recurrence":10,
                   "p":display_p(q(a,45-a,10-a,25+a))}
                  for a in range(11)]
    match = [x["treated_recurrence"] for x in all_fisher
             if 0.17275 <= x["p"] < 0.17285]
    assert match==[8]
    sensitivity=[]
    for drop in range(5):
        for drop_exposed in range(drop+1):
            t,u = 45-drop_exposed,35-(drop-drop_exposed)
            fp=q(8,t-8,2,u-2)
            if F("0.17275")<=fp<F("0.17285"):
                sensitivity.append([t+u,t,u,display_p(fp)])
    assert len(sensitivity)==1 and sensitivity[0][0:3]==[80,45,35]
    subset_written=q(8,37,2,28)
    grade_known=q(8,37,2,27)
    stage=q(7,15,3,55)
    endocrine=q(6,13,4,57)
    assert round(float(stage),4)==.0035
    # Round-half-up as used in the table. The prose’s 26.6% with 21 needs n=79.
    menopause_n=[n for n in range(21,81) if nearest_percent(21,n,1)==26.6]
    assert menopause_n==[79]
    assert nearest_percent(21,80,1)==26.3
    res={
      "Gui_2012_to_Gouy_2019_Table4":{
        "Gui_original_report_patient_n":40,"Gui_original_recurrences_by_IA_IC":[0,2],
        "Gouy_Gui_IA_total_by_FSS_radical":[19,9],
        "Gouy_Gui_IC_total_by_FSS_radical":[9,3],
        "Gouy_Gui_IA_FSS_recurrences_printed":2,
        "Gouy_Gui_IA_radical_recurrences_printed":None,
        "Gouy_Gui_IC_FSS_and_radical_recurrences_printed":[0,0],
        "Gouy_visible_IA_recurrence_count_sum":[num_sum(ia_fss_events),num_sum(ia_radical_events)],
        "Gouy_printed_IA_recurrence_count_total":[ia_t4[0],ia_t4[2]],
        "Gouy_visible_IA_FSS_sum_excluding_Gui_IA_two":num_sum(ia_fss_events)-2,
        "Gouy_nominal_visible_IA_denominator_sum":[num_sum(fss_denoms),num_sum(radical_denoms)]
      },
      "IA_transfer":{
        "Gouy_2019_table4":[ia_t4,rate_set(ia_t4)],
        "Gouy_2019_discussion_rounded_FSS_radical":[8,3],
        "JCM_2021_review":[ia_2021,rate_set(ia_2021)],
        "CN_2022_consensus_rounded_FSS_radical_postrelapse_death":[8,6,70],
        "Gouy_2019_IA_deaths_among_relapses":[19,27,rfpc(19,27)],
        "denominator_differences_Table4_minus_2021":[ia_t4[1]-ia_2021[1],ia_t4[3]-ia_2021[3]],
        "radical_difference_2021_minus_Table4_percentage_points":
            round(float(100*(F(6,97)-F(6,121))),8)
      },
      "Gouy_own_23_aggregates":{
        "stage_rows_column_sums":local_table2_sum,"printed_total_row":local_table2_printed,
        "abstract_total_recurrences":8,"abstract_total_chemotherapy":7,
        "abstract_and_Table2_IA_DOD":1,"discussion_IA_DOD":2,
        "IA_relapses":rec_ia[0],"IA_initial_n":rec_ia[1],
        "IA_DOD_fraction_among_relapses_percent":[rfpc(x,2) for x in area_death_counts]
      },
      "Yang_2021_CMJ_80_aggregates":{
        "Table1_menopause":[59,21,80],"Table1_postmenopause_printed_percent":26.3,
        "prose_postmenopause_printed_percent":26.6,
        "postmenopause_21_over_80_percent":rfpc(21,80),
        "compatible_denominators_up_to_80_for_prose_26_6":menopause_n,
        "Table1_histology_well_moderate_poor_unknown":[5,24,50,1],
        "Table1_moderate_plus_poor":74,"prose_moderate_plus_poor":75,
        "prose_initial_treated_untreated_for_moderate_poor":[45,30],
        "prose_fertility_sparing_no_adjuvant_chemotherapy":[45,23,23],
        "fertility_group_sum_excess_if_complementary":23+23-45,
        "printed_treatment_P":.1728,
        "full_n80_45_treated_10_events_Fisher_matches":match,
        "Fisher_P_full_n80_if_8_treated_2_untreated":display_p(q(8,37,2,33)),
        "Fisher_P_for_same_events_in_prose_45_30":display_p(subset_written),
        "Fisher_P_for_same_events_in_grade_known_45_29":display_p(grade_known),
        "Fisher_P_rounding_1728_when_at_most_4_non_events_omitted":sensitivity,
        "Fisher_P_stage_ge_IC_7_of_22_vs_3_of_58":display_p(stage),
        "Fisher_P_binary_nonhormonal_6_of_19_vs_4_of_61":display_p(endocrine),
        "reported_nonhormonal_P":.0114
      },
      "cohort_definition_checks":{
        "Yang_2018_FSS_and_Yang_2021_FSS":[52,45],
        "minimum_exclusion_or_definition_difference_if_nested":7,
        "Yang_2018_FSS_reported_recurrences_deaths":[6,3],
        "Kang_2025_independent_publication_N_and_stage_counts":[50,[46,1,1,2]],
        "Kang_2025_histology_totals_well_moderate_poor_separately_retiform":[4,20,20,6]
      }
    }
    assert sum(res["cohort_definition_checks"]["Kang_2025_histology_totals_well_moderate_poor_separately_retiform"])==50
    print(json.dumps(res, ensure_ascii=False, sort_keys=True, indent=2))


if __name__=="__main__":
    main()
