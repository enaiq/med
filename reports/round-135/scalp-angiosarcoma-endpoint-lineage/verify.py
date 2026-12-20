#!/usr/bin/env python3
"""Offline numerical check of aggregate published statements in sources.json."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from math import erfc, exp, expm1, log, sqrt
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parent
SRC = json.loads((ROOT / "sources.json").read_text(encoding="utf-8"))["aggregates"]
Q = NormalDist().inv_cdf(0.975)

def pct(num, den):
    return round(float(Fraction(100 * num, den)), 9)

def rounded(x, digits):
    return float(Decimal(str(x)).quantize(Decimal(10) ** -digits, rounding=ROUND_HALF_UP))

def wald(hr_ci):
    hr, l, u = hr_ci
    lo, hi = log(l), log(u)
    se = (hi - lo) / (2 * Q)
    return {"log_ci_center_hr": round(exp((lo + hi) / 2), 10),
            "se": round(se, 10), "p": round(erfc(abs(log(hr)) / (se * sqrt(2))), 12)}

def finite_binary_cox_bound(hr, n):
    # Breslow/Efron/no-tie fixed 0/1 covariate, unit weights, finite MLE;
    # D≤n and I(b)≤D/4. Wald and LR bound are the same.
    # Binary risk variance gives |(log I)'|≤1, so the score/Info(0) is bounded.
    b = abs(log(hr))
    z0, zs = sqrt(n) * b / 2, sqrt(n) * expm1(b) / 2
    return {"outer_hr": hr, "llr_or_wald_p_lower": round(erfc(z0 / sqrt(2)), 12),
            "same_partial_likelihood_score_p_lower": round(erfc(zs / sqrt(2)), 12)}

w = SRC["shanghai_cancer"]
site_sums = list(map(sum, zip(*w["site_recurrence_rows"])))
total_known = sum(w["full_table_recurrence"][:2])
unknown_sites_n = w["cohort"] - sum(w["site_ns"])
breast = w["site_recurrence_rows"][3]
unknown_oneway = w["site_ns"][3] - sum(breast[:2])
unknown_other_named = sum(row[-1] for row in w["site_recurrence_rows"][:3])
unknown_twoway = w["full_table_recurrence"][2] - unknown_sites_n - unknown_other_named
postbaseline_min = w["body_recurrence"] - w["baseline_metastasis"]
assert site_sums == [63, 50, 96] and total_known == w["followed"]
assert w["body_recurrence"] == site_sums[0] != w["abstract_recurrence"] == w["conference_recurrence"]
assert unknown_oneway == unknown_twoway == 10 and unknown_sites_n == 1
assert rounded(pct(w["body_recurrence"], w["followed"]), 1) == w["body_recurrence_percent"]
assert rounded(wald(w["os_treatment_control"])["p"], 3) == w["os_treatment_control_p"]
assert w["conference_5yr_dfs_percent"] == w["body_5yr_dfs_percent"]
assert w["conference_5yr_os_percent"] == w["body_5yr_os_percent"]

z = SRC["zhongshan_scalp"]
z_n = z["n"]
assert sum(z["table_I_morphology_n"]) == sum(z["table_II_morphology_n"]) == z_n
assert sum(z["both_size_n"]) == z_n
assert z["table_II_size_labels"] == ["≤5", "<5"] and z["both_size_n"][1] > z["both_size_n"][0]
for t in ("I","II"):
    assert [rounded(pct(x,z_n),0) for x in z[f"table_{t}_morphology_n"]] == z[f"table_{t}_morphology_percent"]
assert [rounded(x,3) for x in z["age_original_figures_p"]] == z["age_table_p"]
assert rounded(z["p_Results"][1],3) == z["p_table_II"][1]
assert sum(z["n_surgery_by_modality"]) == z["n_surgery_whole"]
assert z["n_surgery_whole"] + z["n_no_surgery"] == z_n

h = SRC["pang_hk"]
hr, l, u, p = h["deep_row"]
assert h["age_row"][0] > h["age_row"][2] and hr < l
one_rounding_unit = Decimal("0.05")
l_min = float(Decimal(str(l)) - one_rounding_unit)
u_max = float(Decimal(str(u)) + one_rounding_unit)
deep_text_min = float(Decimal(str(h["deep_text"][0])) - one_rounding_unit)
assert deep_text_min > 1 / l_min
assert h["dfs_satellite_abstract"][0] < 1 < h["dfs_satellite_results"][0]
step = Decimal("0.005")
hr_abs_edge = float(Decimal(str(h["dfs_satellite_abstract"][0])) - step)
hr_body_edge = float(Decimal(str(h["dfs_satellite_results"][0])) + step)
bounds = [finite_binary_cox_bound(edge, h["n_cohort"]) for edge in (hr_abs_edge, hr_body_edge)]
p_01_rounding_upper = .015
assert min(t[k] for t in bounds for k in ("llr_or_wald_p_lower","same_partial_likelihood_score_p_lower")) > p_01_rounding_upper
p_for_centered_deep_interval_outer = wald((sqrt(l_min*u_max),l_min,u_max))["p"]
assert p_for_centered_deep_interval_outer < .005

lu = SRC["domestic_citation"]
assert lu["lu_quoted_median_months"] == lu["source_resection_median_months"] != lu["source_all_median_months"]
assert sum(lu["lu_followup_status_counts"]) == lu["n"]
reg = SRC["regional_comparator"]
assert sum(reg["site_ns"]) == reg["cohort"]
assert reg["disease_deaths"] + reg["other_deaths"] == reg["total_deaths"]
assert sum(reg["tianjin_stage_ns"]) == sum(reg["tianjin_loc_ns"]) == reg["benchmark_earlier_tianjin_cohort"]
assert rounded(wald(reg["bernstein_cox_os"])["p"],2) == reg["bernstein_printed_p"]

out = {
    "wang_2017_and_2015": {
        "conference_and_final_abstract_count": w["conference_recurrence"],
        "conference_and_final_abstract_count_over_113_pct": pct(w["abstract_recurrence"],w["followed"]),
        "full_report_count_and_pct": [w["body_recurrence"],pct(w["body_recurrence"],w["followed"])],
        "headline_discrepant_count": w["abstract_recurrence"] - w["body_recurrence"],
        "known_positive_negative": total_known, "known_primary_site_n": sum(w["site_ns"]),
        "body_followup_outcome_sum": sum(w[x] for x in ("body_cause_deaths","body_other_deaths","body_alive_with","body_alive_without")),
        "site_row_sums": [sum(a) for a in w["site_recurrence_rows"]],
        "site_column_sums": site_sums, "full_recurrence_table_column_total": w["full_table_recurrence"],
        "head_neck_recurrence_status_known": sum(w["site_recurrence_rows"][1][:2]),
        "head_neck_recurrence_pct_status_known_only": pct(w["site_recurrence_rows"][1][0],sum(w["site_recurrence_rows"][1][:2])),
        "breast_missing_if_other_cells_retained_row_and_col": [unknown_oneway,unknown_twoway],
        "if_same_endpoint_status_first_observable_after_baseline_min": postbaseline_min,
        "min_pct_of_positive": pct(postbaseline_min,w["body_recurrence"]),
        "min_pct_of_full_followup": pct(postbaseline_min,w["followed"]),
        "dfs_event_as_predictor_ci_check": wald(w["dfs_recurrence_predictor"]),
        "os_treatment_control": wald(w["os_treatment_control"]),
        "os_grade_control": wald(w["os_grade_control"])
    },
    "zhang_2019_and_2020": {
        "table_I_n": z["table_I_morphology_n"], "table_II_n": z["table_II_morphology_n"],
        "same_frame_morphology_min_label_moves": sum(abs(a-b) for a,b in zip(z["table_I_morphology_n"],z["table_II_morphology_n"]))//2,
        "strict_subset_exceeds_parent_n_if_same_field": z["both_size_n"][1]-z["both_size_n"][0],
        "table_I_size_labels": z["table_I_size_labels"], "table_II_size_labels":z["table_II_size_labels"],
        "p_os_rfs": {k:z[k] for k in ("p_Results","p_table_II","p_original_legends","p_corr_legends")},
        "positive_age_p_at_three_digits": [rounded(x,3) for x in z["age_original_figures_p"]],
        "positive_rfs_results_p_at_three_digits": rounded(z["p_Results"][1],3)
    },
    "pang_li_2016": {
        "model_table_n_and_all_surgery_n": [h["n_table_cox"],h["n_surgery"]],
        "age_printed_hr_ci_p":h["age_row"], "deep_printed_hr_ci_p":h["deep_row"],
        "reciprocal_printed_deep_ci":[round(1/u,10),round(1/l,10)],
        "reciprocal_ci_outer_limits_allow_rounding":[round(1/u_max,10),round(1/l_min,10)],
        "conditional_max_same_wald_two_sided_p_for_centered_deep_ci":p_for_centered_deep_interval_outer,
        "printed_dfs_satellite_rr_p": [h["dfs_satellite_abstract"],h["dfs_satellite_results"]],
        "two_decimal_p01_outer_max": p_01_rounding_upper,
        "conditional_standard_binary_cox_dfs_p_bounds_using_d_le_38": bounds,
        "local_recurrence_annotations_pdf_and_html":[h["local_recurrence_reported_pdf_model"],h["local_recurrence_reported_html_model"]]
    },
    "chinese_citation_trace":{
        "lu_pct_case_mix_head_neck":pct(lu["head_and_neck"],lu["n"]), "lu_pct_scalp":pct(lu["scalp"],lu["n"]),
        "zheng_all_and_resection_subgroup_medians_months": [lu["source_all_median_months"],lu["source_resection_median_months"]],
        "lu_quoted_median_and_own_mean_months": [lu["lu_quoted_median_months"],lu["lu_mean_survival_months"]],
        "lu_local_recurrence_percent_positive_control":pct(lu["lu_local_recurrence"],lu["n"]),
        "lu_distant_metastasis_percent_positive_control":pct(lu["lu_distant_metastasis"],lu["n"]),
        "bernstein_external_cox_positive_control":wald(reg["bernstein_cox_os"])
    }
}
print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))
