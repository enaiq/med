#!/usr/bin/env python3
"""Offline, standard-library checks on public study aggregates only."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path

S = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
A = S["dbouk_jco_2022"]
B = S["blackford_jama_oncol_2024"]
C = S["poh_communications_medicine_2026"]
D = S["wang_china_oncology_2025"]
E = S["asge_2022_calderwood"]
F = S["canto_2018_and_2020"]
G = S["yachida_nature_2010"]

def rate(n, d, k=1, digits=9):
    return round(k * n / d, digits)

def percent(n, d):
    return rate(n, d, 100)

def pct_as_printed(n, d, ndigits):
    return float((Decimal(100) * Decimal(n) / Decimal(d)).quantize(Decimal(1).scaleb(-ndigits), rounding=ROUND_HALF_UP))

inside = A["caps1_5_stage_figure4A_screen_detected"]
outside = A["caps1_5_stage_figure4B_outside_surveillance"]
full = [i + j for i, j in zip(inside, outside)]
poh = C["dbouk_row_stage_I_to_IV"]
ninside, nout, nfull = sum(inside), sum(outside), sum(full)
ratepy = A["caps5_person_years_in_followed_group"]
t = A["discussion_printed_years_per_PDac"]
all_events = A["caps5_diagnosed_pdac_total"]
found_by_screen = A["caps5_screen_detected_pdac"]
prev = A["caps1_5_pdac_previously_reported_in_caps1_4"]
new_earlier = A["caps1_5_pdac_additional_old_cohorts_followup"]
capa, capb = B["CAPS_AJCC_Stage_I_to_IV_Table2"], B["SEER_AJCC_Stage_I_to_IV_Table2"]
hf, sf = B["full_CAPS_SEER_OS_five_year_pct"], B["screen_detected_CAPS_SEER_OS_five_year_pct"]
t_molecular = G["mean_phase_years_x10"]
number_compatible_with_discussion_rate = [
    n for n in range(1, all_events + 1)
    if abs(Fraction(ratepy, n) - t) <= Fraction(1, 2)
]
assert nfull == C["dbouk_row_total"] == prev + all_events + new_earlier
assert ninside == 19 and nout == 7
assert sum(poh) == nfull
assert sum(capa) == B["caps_pdac_total"] == B["caps_pdac_screen_detected"] + B["prior_followup_dropped_or_overdue"]
assert sum(capb) == B["SEER_matched_n"]
assert A["caps5_only_baseline_at_report"] + A["caps5_followed_after_baseline"] == A["caps5_enrolled"]
assert not number_compatible_with_discussion_rate

result = {
    "JCO_CAPS5_followup_person_time": {
        "discussion_per_1000_person_years": rate(1, t, 1000),
        "maximum_with_all_10_and_reported_4462_per_1000": rate(all_events, ratepy, 1000),
        "screen_detected_9_over_reported_4462_per_1000_descriptive_upper": rate(found_by_screen, ratepy, 1000),
        "minimum_person_years_per_case_assuming_4462_and_maximum_10": rate(ratepy, all_events),
        "count_implied_by_discussion_if_same_person_time_unrounded": rate(ratepy, t),
        "admissible_integer_event_counts_1_to_10_for_nearest_year_report": number_compatible_with_discussion_rate,
        "nominal_fold_vs_reported_denominator_maximum": rate(ratepy, all_events * t),
        "enrollees_per_9_screen_detected_people_distinct_unit": rate(A["caps5_enrolled"], found_by_screen),
        "CAPS1_to_5_all_PDac_per_1000_person_years_positive_control": rate(nfull, A["caps1_5_person_years"], 1000),
        "CAPS1_to_5_person_years_per_PDac_positive_control": rate(A["caps1_5_person_years"], nfull),
        "CAPS5_results_and_discussion_printed_median_os_years":[A["caps5_screen_detected_results_printed_median_OS_years"],A["caps5_screen_detected_discussion_printed_median_OS_years"]]
    },
    "study_lineage": {
        "JCO_Fig1_events_prior_report_CAPS5_old_followup":[prev,all_events,new_earlier],
        "fraction_of_JCO_26_already_in_early_CAPS_report":rate(prev,nfull),
        "Canto_2018_2020_parent_n_and_PDac": [F["CAPS1_4_people"],F["CAPS1_4_PDac_cases"]],
        "JCO_2022_versus_JAMA_2024_aggregate_screen_and_outside": [[ninside,nout],[B["caps_pdac_screen_detected"],B["prior_followup_dropped_or_overdue"]]],
    },
    "JCO_Fig4_and_Poh_table3": {
        "screen_detected_stages":inside,"outside_surveillance_stages":outside,
        "source_total_stage_counts":full,"Poh_table_3_stage_counts":poh,
        "Poh_minus_source":[j-i for i,j in zip(full,poh)],
        "source_stage_I_and_IV_pct":[percent(full[0],nfull),percent(full[3],nfull)],
        "poh_stage_I_and_IV_pct":[percent(poh[0],nfull),percent(poh[3],nfull)],
        "source_stage_IV_in_screen_exact_pct":percent(inside[3],ninside),
        "source_stage_IV_fig4A_and_body_prints":[A["caps1_5_stage_IV_figure4A_pct_screen_group"],A["caps1_5_stage_IV_text_pct_screen_group"]],
    },
    "JAMA_key_points_and_China_Oncology": {
        "CAPS_AJCC_Stage_I_and_II_pct":[percent(i,sum(capa)) for i in capa[:2]],
        "SEER_AJCC_Stage_I_and_II_pct":[percent(i,sum(capb)) for i in capb[:2]],
        "key_points_Stage_I_pct":[B["key_points_high_risk_Stage_I_pct"], B["key_points_SEER_Stage_I_pct"]],
        "CAPS_stage_labels_that_round_to_key_points_I_pct": [k for k,n in zip("I II III IV".split(),capa) if pct_as_printed(n,sum(capa),0)==B["key_points_high_risk_Stage_I_pct"]],
        "Wang_five_year_pair_matches_full_CAPS_26":[D["cited_five_year_OS_pct"]==hf,D["cited_five_year_OS_pct"]==sf],
        "full_five_year_survival_rounded_ratio":rate(*hf),
        "screen_detected_five_year_survival_rounded_ratio":rate(*sf),
        "full_five_year_absolute_percentage_point_gain":hf[0]-hf[1],
        "screen_detected_five_year_absolute_percentage_point_gain":sf[0]-sf[1],
        "full_HR_control_to_CAPS":B["full_CAPS_observed_control_HR_CAPS_reference"],
        "inverted_full_HR_CAPS_to_control":rate(1,B["full_CAPS_observed_control_HR_CAPS_reference"]),
        "reported_HR_after_lead_time_3_6_12_months": B["hazard_ratios_SEER_vs_CAPS_with_lead_time"],
        "known_tumor_location_body_or_tail_pct":[percent(v[1],sum(v)) for v in [B["known_tumor_location_HEAD_BODY_OTHER_CAPS"],B["known_tumor_location_HEAD_BODY_OTHER_SEER"]]],
        "distal_surgery_among_recorded_operations_pct":[percent(v[1],sum(v)) for v in [B["known_surgical_type_WHIPPLE_DISTAL_TOTAL_CAPS"],B["known_surgical_type_WHIPPLE_DISTAL_TOTAL_SEER"]]],
    },
    "ASGE_2022_endpoints":{"screening_yield_studies_and_people":[E["studies_yield"],E["nominal_yield_people"]],
                          "all_cause_survival_source_studies":E["studies_with_all_cause_survival"],
                          "PDAC_mortality_studies_in_their_search":E["tumour_specific_mortality_studies_found"]},
    "Yachida_model_clock": {
        "phases_years":[v/10 for v in t_molecular],
        "phase_sd_years_not_combined":[v/10 for v in G["sd_phase_years_x10"]],
        "cumulative_from_initial_model_mutation_years":[sum(t_molecular[:i])/10 for i in (1,2,3)],
        "approx_21_year_EndPoint_nearest":G["events"][-1],
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
