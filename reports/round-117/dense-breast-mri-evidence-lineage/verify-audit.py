#!/usr/bin/env python3
"""Audit published aggregate numerals; Python standard library, no network."""
import json
from fractions import Fraction as F
from math import comb, log, sqrt
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
M = D["lian_table_1_figures_2_to_6"]
R1 = D["dense_2019_tables_2_3"]
R2 = D["dense_2021_second_round_methods_and_table_1"]

def rounded_interval(hundredths):
    """Two-place published value, conservative closed interval."""
    return F(2 * hundredths - 1, 200), F(2 * hundredths + 1, 200)

def overlap(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])

def summarize_interval(bounds):
    return [round(float(x), 9) for x in bounds]

def ratio(n, d):
    return round(n / d, 12)

def per1000(n, d):
    return round(1000 * n / d, 9)

def mcnemar_exact(k, m):
    return min(1, sum(comb(k + m, i) for i in range(min(k, m) + 1)) / (2 ** (k + m - 1)))

panels = []
for study, n, se, sp, p, m, score, gated, t3 in M["rows"]:
    se0, se1 = rounded_interval(se)
    sp0, sp1 = rounded_interval(sp)
    pl, ph = rounded_interval(p)
    ml, mh = rounded_interval(m)
    p_expected = (se0 / (1 - sp0), se1 / (1 - sp1))
    m_expected = ((1 - se1) / sp1, (1 - se0) / sp0)
    score_expected = (log(pl / mh), log(ph / ml))
    ppoint, mpoint = F(p, 100), F(m, 100)
    implied_sp = (ppoint - 1) / (ppoint - mpoint)
    implied_se = ppoint * (1 - implied_sp)
    panels.append({
        "study": study,
        "LRp_printed": p / 100,
        "LRp_range_from_Se_Sp": summarize_interval(p_expected),
        "LRp_compatible": overlap(p_expected, (pl, ph)),
        "LRn_printed": m / 100,
        "LRn_range_from_Se_Sp": summarize_interval(m_expected),
        "LRn_compatible": overlap(m_expected, (ml, mh)),
        "diagnostic_score_printed": score / 100,
        "log_DOR_range_from_figure_LRs": summarize_interval(score_expected),
        "diagnostic_score_compatible_with_figure_LRs": overlap(score_expected, rounded_interval(score)),
        "Se_and_Sp_implied_by_printed_LR_centers": summarize_interval((implied_se, implied_sp)),
    })

n_table = sum(x[1] for x in M["rows"])
n_both = R2["MRI_completed_again"]
first_mri = R1["MRI_completed"]
invited_n, control_n = R1["invited"], R1["mammography_only"]
never_mri = invited_n - first_mri
first_fp = R1["MRI_recalled"] - R1["screen_detected_cancers"]
first_tp = R1["screen_detected_cancers"]
first_fn = R1["interval_cancers_among_MRI_completed"]
first_neg = first_mri - first_tp - first_fn
second_tp = R2["screen_detected_cancers"]
second_fp = R2["MRI_recalled"] - second_tp
second_neg_at_screen = n_both - second_tp
first_e = R1["interval_cancers_among_invited"]
control_e = R1["interval_cancers_among_mammography_only"]
assert first_mri == R2["MRI_completed_prior_round"]
assert first_e == first_fn + R1["interval_cancers_among_nonattendees"]
assert n_table == M["table_nominal_n"]
assert len(panels) == 10

# Condition: the second round's published detections serve as the FIG 2 numerator.
r2row = next(x for x in M["rows"] if x[0] == "Veenhuizen 2021")
lo, hi = rounded_interval(r2row[2])
second_cond_n_disease = [d for d in range(second_tp, n_both + 1) if lo <= F(second_tp, d) <= hi]
lo, hi = rounded_interval(r2row[3])
second_cond = []
for d in second_cond_n_disease:
    n_neg = n_both - d
    counts = [fp for fp in range(n_neg + 1) if lo <= F(n_neg - fp, n_neg) <= hi]
    second_cond.append({
        "cancer_total": d, "missed_cancer_count": d - second_tp,
        "false_positive_required_range_from_figure_3": [min(counts), max(counts)],
        "false_positive_reported_recall_basis": second_fp,
    })

guideline = {}
for key, item in D["china_2021_guideline_recommendation_on_MRI"].items():
    l, u = item["LRp_CI"]
    guideline[key] = {"point": item["LRp"], "CI": [l, u],
                      "point_in_CI": l <= item["LRp"] <= u,
                      "upper_gap_if_outside": round(max(0, item["LRp"] - u), 9),
                      "CI_geometric_center": round(sqrt(l * u), 9),
                      "LRp_common_operating_point_proxy": round(item["Se"] / (1 - item["Sp"]), 9)}

E = D["ea1141_tables_and_results"]
B = D["acrin_6666"]
A = D["famrisc"]
out = {
    "figure_paper_points": {
        "Se_figure_vs_text": [M["combined_Se_Fig_2_x100"], M["combined_Se_abstract_results_discussion_x100"]],
        "Se_text_minus_figure_percentage_points": M["combined_Se_abstract_results_discussion_x100"][0] - M["combined_Se_Fig_2_x100"][0],
        "Sp_figure_vs_abstract_discussion": [M["combined_Sp_Fig_3_results_x100"], M["combined_Sp_abstract_discussion_x100"]],
        "Sp_abstract_discussion_minus_figure_percentage_points": M["combined_Sp_abstract_discussion_x100"][0] - M["combined_Sp_Fig_3_results_x100"][0],
        "Table_3_Se_percent_range": [min(x[-1] for x in M["rows"]), max(x[-1] for x in M["rows"])],
    },
    "same_single_2x2_figure_point_compatibility": {
        "rows_total": len(panels),
        "LRp_compatible": sum(x["LRp_compatible"] for x in panels),
        "LRn_compatible": sum(x["LRn_compatible"] for x in panels),
        "positive_control_diagnostic_score_compatible_with_figures_4_5": sum(x["diagnostic_score_compatible_with_figure_LRs"] for x in panels),
        "rows": panels,
    },
    "cohort_arithmetic": {
        "nominal_sum": n_table,
        "dense_first_and_second_guaranteed_participant_overlap": n_both,
        "guaranteed_repeat_share_of_nominal_n": ratio(n_both, n_table),
        "upper_bound_distinct_people_in_table_1": n_table - n_both,
        "fraction_second_round_of_actual_first_MRI": ratio(n_both, first_mri),
        "mammography_gate_counts_characteristics_table1_table4": [
            M["stated_combined_and_gated_in_characteristics"][1],
            sum(x[-2] for x in M["rows"]),
            M["stated_combined_and_gated_in_table4"][1],
        ],
        "gated_row_lower_bound_after_checking_second_round_source": sum(x[-2] for x in M["rows"]) + int(R2["requires_second_negative_mammogram"]),
        "acrin_MRI_complete_fraction_of_parent": ratio(B["MRI_complete"], B["mammography_US_consented"]),
        "acrin_MRI_plus_mammography_plus_US": {"sensitivity": ratio(B["MRI_M_US_true_positive"], B["MRI_M_US_disease_positive"]),
                                             "specificity": ratio(B["MRI_M_US_true_negative"], B["MRI_M_US_disease_negative"])},
        "famrisc_randomized_total": A["randomized_to_MRI_plus_M"] + A["randomized_to_M_only"],
        "famrisc_randomized_M_only": A["randomized_to_M_only"],
    },
    "dense_intent_to_screen_vs_attendance": {
        "randomized_total": invited_n + control_n,
        "MRI_attendance_fraction": ratio(first_mri, invited_n),
        "MRI_invited_but_did_not_attend": never_mri,
        "fraction_of_invitation_arm_interval_cancers_among_nonattendees": ratio(R1["interval_cancers_among_nonattendees"], first_e),
        "per_1000_by_group": {
            "invitation_ITT": per1000(first_e, invited_n),
            "mammography_only_ITT": per1000(control_e, control_n),
            "MRI_actual_descriptive": per1000(first_fn, first_mri),
            "declined_MRI_descriptive": per1000(R1["interval_cancers_among_nonattendees"], never_mri),
        },
        "ITT_unadjusted_RR": ratio(first_e * control_n, invited_n * control_e),
        "ITT_unadjusted_absolute_decrease_per_1000": round(1000 * (control_e / control_n - first_e / invited_n), 9),
        "accepted_vs_all_controls_descriptive_not_randomized_RR": ratio(first_fn * control_n, first_mri * control_e),
    },
    "dense MRI round 1 and round 2": {
        "first_detected_per_1000_exams": per1000(first_tp, first_mri),
        "second_detected_per_1000_exams": per1000(second_tp, n_both),
        "both_per_1000_exams_descriptive": per1000(first_tp + second_tp, first_mri + n_both),
        "MRI_unique_first_and_second": first_mri,
        "MRI_exam_total_first_and_second": first_mri + n_both,
        "first_positive_if_screen_detected_plus_24mo_interval_reference_n": first_tp + first_fn,
        "first_Se_if_same_reference": ratio(first_tp, first_tp + first_fn),
        "first_Sp_if_same_reference": ratio(first_neg - first_fp, first_neg),
        "first_FPR_per_1000_first_round_disease_negative": per1000(first_fp, first_neg),
        "second_FPR_per_1000_at_screening_basis": per1000(second_fp, second_neg_at_screen),
        "second_PPV_recall": ratio(second_tp, R2["MRI_recalled"]),
        "second_PPV_biopsy": ratio(second_tp, R2["MRI_biopsied"]),
        "conditional_using_second_round_screen_detections_as_figure_2_numerator": second_cond,
    },
    "china_2021_MRI_guideline": guideline,
    "EA1141_distinct_event_controls": {
        "AB_MRI_specificity": ratio(*E["AB_MRI_Sp"]), "DBT_specificity": ratio(*E["DBT_Sp"]),
        "AB_MRI_additional_imaging": ratio(*E["AB_MRI_additional_imaging"]),
        "DBT_additional_imaging": ratio(*E["DBT_additional_imaging"]),
        "AB_MRI_invasive_per_1000": per1000(E["AB_MRI_invasive_detected"], E["participants_both"]),
        "DBT_invasive_per_1000": per1000(E["DBT_invasive_detected"], E["participants_both"]),
        "paired_exact_McNemar_invasive": mcnemar_exact(E["only_AB_MRI_invasive"], E["only_DBT_invasive"]),
    },
    "BRAID_arm_detection_descriptive_per_1000": {
        k: {"all": per1000(x["cancers"], x["exams"]), "invasive": per1000(x["invasive"], x["exams"])}
        for k, x in D["braid_2025_aggregate_detection"].items()
    },
}
assert out["same_single_2x2_figure_point_compatibility"]["LRp_compatible"] == 0
assert out["same_single_2x2_figure_point_compatibility"]["LRn_compatible"] == 0
assert out["same_single_2x2_figure_point_compatibility"]["positive_control_diagnostic_score_compatible_with_figures_4_5"] == 10
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
