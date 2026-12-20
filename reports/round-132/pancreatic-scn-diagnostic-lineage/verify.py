#!/usr/bin/env python3
"""Reproduce the SCN publication audit using only public aggregate counts."""
import json
from fractions import Fraction as F
from math import erfc, log, sqrt


def pct(k, n):
    return round(float(F(k, n)) * 100, 8)


def printed_counts(n, displayed):
    """Integer numerators compatible with nearest one-decimal percent."""
    d = F(displayed)
    return [k for k in range(n + 1) if d - F(1, 20) <= F(100*k, n) < d + F(1, 20)]


def section(incident, total, missing, none):
    e = sum(incident)
    observed = e + none
    return {"grades_A_B_C": incident, "none": none, "unknown": missing,
            "column_n": total, "printed_sum": observed + missing,
            "gap": total - observed - missing,
            "printed_known_percent": pct(e, observed),
            "rate_with_published_unknown_percent": pct(e, total-missing),
            "none_when_partition_is_complete": total-missing-e}


def confusion(tp, truth_pos, truth_neg, right):
    fn, tn = truth_pos-tp, right-tp
    fp = truth_neg-tn
    assert min(tp, fn, tn, fp) >= 0
    return {"TP": tp, "FN": fn, "TN": tn, "FP": fp,
            "sensitivity_percent": pct(tp, truth_pos),
            "specificity_percent": pct(tn, truth_neg),
            "accuracy_percent": pct(right, truth_pos+truth_neg),
            "balanced_accuracy_percent": round(float(F(tp, truth_pos)+F(tn, truth_neg))*50,8)}


def main():
    idx_dge = section([5, 1, 0], 99, 9, 49)
    idx_pf = section([36, 5, 0], 99, 9, 49)
    path_dge = section([53, 14, 5], 678, 69, 537)
    path_pf = section([206, 52, 4], 678, 82, 334)
    assert [row["gap"] for row in (idx_dge, idx_pf, path_dge, path_pf)] == [35, 0, 0, 0]
    assert idx_dge["none_when_partition_is_complete"] == 84
    # Rate alone has two possible denominators when the reported unknown count is ignored.
    dge_n_alone = [n for n in range(6, 100) if 6 in printed_counts(n, "6.7")]
    assert dge_n_alone == [89, 90] and 99-9 in dge_n_alone
    observed = [560, 7, 3, 15]
    missing = 93
    single_prose, pathological = 649, 678
    assert sum(observed)+missing == pathological
    single_possible = list(range(observed[0], observed[0]+missing+1))
    assert single_prose in single_possible
    close_percent = lambda a, b: int(F(1000*a, b)+F(1,2))/10
    assert close_percent(observed[0], sum(observed)) == close_percent(single_prose, pathological) == 95.7
    # Conditions all come from public aggregate label margins.
    population = [678, 495, 365, 713]
    index_mix = [83, 3, 9, 4]
    published_rates = ["0.6", "32.1", "10.4", "12.3"]
    compatible = [printed_counts(n, x) for n,x in zip(population,published_rates)]
    assert compatible == [[4], [159], [38], [88]]
    cancer = [c[0] for c in compatible]
    assert sum(population)==2251 and sum(index_mix)==99
    observed_scn = F(cancer[0], population[0])
    weighted_printed = sum(F(c) * F(x) / 100 for c,x in zip(index_mix,published_rates))
    weighted_exact = sum(F(c*m,n) for c,m,n in zip(index_mix,cancer,population))
    assert weighted_printed == F(2889,1000)
    # Independent check enumerates all allowed malignant counts REMOVED, with no microdata.
    pathology_remaining = [[m-x for x in range(max(0,m-(n-s)),min(m,s)+1)]
                           for n,m,s in zip(population,cancer,index_mix)]
    remaining_counts = [[min(a),max(a)] for a in pathology_remaining]
    extrema = [sum(F(s*x[i], n-s) for n,s,x in zip(population,index_mix,remaining_counts)) for i in (0,1)]
    assert extrema[0] <= weighted_exact <= extrema[1]
    malignant_index_extrema = [sum(m-x[i] for m,x in zip(cancer,remaining_counts)) for i in (1,0)]
    assert malignant_index_extrema == [0,20]
    # Printed 13.7% has a well-defined integer implication only if its denominator is 678.
    correctly_matched = printed_counts(678,"13.7")
    assert correctly_matched == [93]
    wu_imaging = {"pathology_SCN_count":678,"index_positive":99,"true_positive":83,
                  "false_positive":16,"PPV_percent":pct(83,99),"false_discovery_percent":pct(16,99),
                  "sensitivity_if_common_frame_percent":pct(83,678),
                  "union_if_common_frame":694,
                  "reported_13_7_compatible_numerator_if_n678":correctly_matched,
                  "count_gap_if_same_threshold":correctly_matched[0]-83}
    assert 83+16==99 and wu_imaging["union_if_common_frame"]==678+99-83
    lin_ok = printed_counts(425, "62.8")
    lin_clinical = printed_counts(161, "25.5")
    assert (lin_ok, lin_clinical) == ([267],[41])
    strict = confusion(3,161,264, lin_ok[0])
    shifted = confusion(lin_clinical[0],161,264,lin_ok[0])
    assert strict["FP"] == 0 and shifted["FP"] == 38
    z = 1.959963984540054
    p = erfc(abs(log(.184)/((log(.184)-log(.042))/z))/sqrt(2))
    # Published CI is descending, and sorting endpoints still puts OR below both.
    assert .025 < min(.184,.042) < max(.184,.042)
    split_p = erfc(abs(log(3.610)/((log(10.107)-log(1.289))/(2*z)))/sqrt(2))
    assert round(p,3)==.025 and round(split_p,3)==.015
    out = {
        "data_basis": "aggregate values in sources.json; arithmetic only",
        "A_DGE_PF_Wu_Table3": {
            "index_positive_DGE":idx_dge,"index_positive_PF":idx_pf,
            "pathology_SCN_DGE":path_dge,"pathology_SCN_PF":path_pf,
            "index_positive_DGE_denominator_from_rate_alone":dge_n_alone,
            "index_positive_DGE_denominator_with_9_unknown":99-9,
            "complete_other_binary_rows_index_positive":
                {name:sum(t) for name,t in {"PF_infection":[1,89,9],
                 "PF_puncture":[3,87,9],"PF_reoperation":[0,90,9],"PF_with_death":[0,90,9],
                 "biliary_fistula":[1,89,9],"VTE":[0,90,9]}.items()},
            "PF_with_death_pathology_SCN_known": {"numerator":1,"denominator":583,"percent":pct(1,583)}
        },
        "B_lesion_count_Wu": {
            "pathology_SCN": {"table_frequency_1_2_3_gt3":observed,
                             "table_unknown":missing,"table_known_n":sum(observed),
                             "table_known_single_percent":pct(560,585),
                             "table_single_over_whole_group_percent":pct(560,678),
                             "prose_single_n":single_prose,"prose_single_percent":pct(649,678),
                             "single_count_possible_range": [min(single_possible), max(single_possible)],
                             "unknown_positions_needed_for_prose":single_prose-observed[0]},
            "index_positive": {"Table1_single":[93,99], "Table4_two_pathology_groups_single":[79,14],
                               "Table4_two_pathology_groups_multiple":[4,2],
                               "single_percent":pct(93,99)},
            "operative_time_printed_unit_hours_aggregate_mean_SD":[243.01,95.64],
            "operative_time_printed_mean_converted_to_days":round(243.01/24,8)
        },
        "C_source_and_weight_model": {
            "labels":["SCN","IPMN","MCN","SPT"],"total_resected":sum(population),
            "pathology_resected_subtypes":population,"published_malignancy_rates_percent":published_rates,
            "integer_counts_compatible_with_printed_subtype_rates":cancer,
            "postoperative_SCN_malignant_fraction_percent":round(float(observed_scn)*100,8),
            "preoperative_Scn_positive_pathology_mix":index_mix,
            "weighted_using_printed_percent_expected_count":str(weighted_printed),
            "weighted_using_printed_percent_risk_percent":round(float(weighted_printed/99)*100,8),
            "weighted_using_reconstructed_counts_risk_percent":round(float(weighted_exact/99)*100,8),
            "if_index_99_is_subset": {
                "remaining_subtype_denominators":[n-s for n,s in zip(population,index_mix)],
                "remaining_subtype_malignant_count_bounds":remaining_counts,
                "weighted_standardized_risk_bounds_percent":[round(float(e/99)*100,8) for e in extrema],
                "index_group_malignant_count_bounds_without_cross_tab":malignant_index_extrema
            }
        },
        "D_diagnostic_aggregates": {
            "Wu":wu_imaging,
            "Lin": {"printed_accuracy_percent":62.8,"true_SCN":161,"true_other":264,
                    "correct_total_if_common_n425":lin_ok[0],
                    "strict_three_matches_if_common_table":strict,
                    "always_non_SCN_accuracy_percent":pct(264,425),
                    "strict_accuracy_increment_percent_points":pct(3,425),
                    "clinical_diagnosis_25_5_compatible_numerator":lin_clinical,
                    "counterfactual_IF_41_clinical_matches_replaces_TP":shifted},
            "Zhu": {"patients_total":231, "pathology_SCN":104, "pathology_other":127,
                    "exact_preop_correct":19+15,"case_detection_percent":pct(19+15,104),
                    "duct_printed_OR_CI_lower_CI_upper_P":[.025,.184,.042,.025],
                    "duct_conditional_Wald_relabel_OR_lower_inferred_upper_P":[.184,.042,round(.184**2/.042,8),round(p,8)],
                    "solid_printed_OR_CI_lower_CI_upper_P":[.334,.107,1.039,.058],
                    "septation_positive_control_p":round(split_p,8)},
            "Zhang_lesion_series": {"SCN_patients":294,"SCN_lesions":300,
                                   "36_3_percent_compatible_lesion_count":printed_counts(300,"36.3"),
                                   "31_3_percent_compatible_lesion_count":printed_counts(300,"31.3"),
                                   "16_3_percent_compatible_lesion_count":printed_counts(300,"16.3")},
            "known_MCN_vs_SCN_control_41":confusion(18,21,20,34)
        }
    }
    assert sum([104,127])==231 and sum([19,15])==34
    assert out["D_diagnostic_aggregates"]["Zhang_lesion_series"]["36_3_percent_compatible_lesion_count"]==[109]
    print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False))


if __name__=="__main__":
    main()
