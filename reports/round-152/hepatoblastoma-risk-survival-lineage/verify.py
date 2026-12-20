#!/usr/bin/env python3
"""Recalculate published aggregate constraints; standard library, no network."""
from calendar import monthrange
from json import dumps, loads
from math import ceil, erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

def rounded(x):
    return round(x, 10)

def wald_row(hr, lo, hi, p, unit=0.001):
    z = NormalDist().inv_cdf(.975)
    half = unit / 2
    se = log(hi / lo) / (2 * z)
    min_se = log((hi - half) / (lo + half)) / (2 * z)
    max_se = log((hi + half) / (lo - half)) / (2 * z)
    min_abs_beta = min(abs(log(hr - half)), abs(log(hr + half)))
    if hr - half <= 1 <= hr + half:
        min_abs_beta = 0
    max_abs_beta = max(abs(log(hr - half)), abs(log(hr + half)))
    p_bounds = [erfc(max_abs_beta / min_se / sqrt(2)),
                erfc(min_abs_beta / max_se / sqrt(2))]
    min_events_wald = 4 / max_se**2
    return {
        "printed_hr": hr,
        "printed_ci": [lo, hi],
        "printed_p": p,
        "geometric_ci_midpoint": rounded(exp((log(lo) + log(hi)) / 2)),
        "implied_se": rounded(se),
        "se_rounding_bound": [rounded(min_se), rounded(max_se)],
        "wald_two_sided_p": rounded(erfc(abs(log(hr)) / se / sqrt(2))),
        "p_rounding_bound": [rounded(v) for v in p_bounds],
        "printed_p_interval_overlaps": max(p_bounds[0], p - half) <= min(p_bounds[1], p + half),
        "wald_binary_event_budget_real_lower": rounded(min_events_wald),
        "wald_binary_event_budget_integer_lower": ceil(min_events_wald),
    }

def compute(data):
    t, h, s = (data[x] for x in ["tang","huang","historical"])
    _, est, lo, hi = t["chic_low_risk_4y_os"]
    c = t["chic_intermediate_4y_os_control"]
    d, y = t["downstaging"], t["followup_cutoff_print"]
    rows = {k: wald_row(*v) for k, v in t["cox_95_binary"].items()}
    hrows = {k: {
        "median_months": v[0],
        "rate_12m_pct": v[1],
        "rate_36m_pct": v[2],
        "worst_rounded_36m_rate_pct": rounded(v[2] - .05),
        "same_KM_median_possible": not (v[0] + .05 < h["median_horizon_months"] and v[2] - .05 > 50)
    } for k,v in h["survival"].items()}
    ci = h["c_index_abstract"]
    ct = h["c_index_survival"]
    assert rows["complications_after_chemotherapy_os"]["wald_binary_event_budget_integer_lower"] == 81
    assert rows["age_3_to_7_vs_under_3_os"]["wald_binary_event_budget_integer_lower"] == t["deaths"]
    assert not rows["complications_after_chemotherapy_efs"]["printed_p_interval_overlaps"]
    assert rows["complications_after_chemotherapy_os"]["printed_p_interval_overlaps"]
    assert all(not v["same_KM_median_possible"] for v in hrows.values())
    assert sum(h["chic_count_table"]) == h["n"] == sum(h["cog_count_table"])
    assert sum(h["chic_count_text"]) == 89
    assert d["to_post_ii"] + d["to_post_iii"] == 48
    assert s["tang_discussion_cites_siopel4_pretext_iv"] == s["siopel4_pretext_iv_transplanted"]
    assert s["siopel2_high_risk"][2:] == s["siopel4_context_panel_values"]
    assert t["risk_comparison_discussion"]["chinese_efs"] == t["cccg_high_risk"][2]
    assert t["risk_comparison_discussion"]["siopel4_efs"] == s["siopel4_high_risk"][2]
    return {
        "tang": {
            "cohort_N": t["total"],
            "observed_deaths": t["deaths"],
            "min_binary_model_SE_with_that_death_budget": rounded(2 / sqrt(t["deaths"])),
            "chic_low_risk_os_ci_same_row": {
                "point": est, "printed_ci": [lo,hi],
                "printed_gap_pp": rounded(lo - est),
                "minimum_gap_under_rounding_pp": rounded((lo-.05) - (est+.05)),
                "intermediate_risk_positive_control_contains_point": c[2] <= c[1] <= c[3]
            },
            "published_cox_rows": rows,
            "downstaging_prose_n_vs_subgroup_sum": [d["prose_total"],d["to_post_ii"]+d["to_post_iii"]],
            "downstaging_prose_pct_vs_two_count_ratios": [d["prose_pct"],rounded(100*d["prose_total"]/d["initial_iv"]),rounded(100*(d["to_post_ii"]+d["to_post_iii"])/d["initial_iv"])],
            "followup_calendar": {"printed": y,"days_in_printed_month": monthrange(y[0],y[1])[1]},
            "matched_second_line_results": t["second_line_psm"],
            "metastatic_comparison":{
                 "discussion_pct":[t["risk_comparison_discussion"]["chinese_efs"],t["risk_comparison_discussion"]["siopel4_efs"]],
                 "same_number_high_risk_total_n":[t["cccg_high_risk"][0],s["siopel4_high_risk"][0]],
                 "metastatic_original_n_in_that_order":[t["metastatic_at_diagnosis"][0],s["siopel4_metastatic"][0]],
                 "metastatic_original_pct_in_that_order":[t["metastatic_at_diagnosis"][2],s["siopel4_metastatic"][2]],
                 "source_horizons_years":[t["metastatic_at_diagnosis"][1],s["siopel4_metastatic"][1]]
            },
        },
        "huang": {
            "same_survival_curve_median_tests": hrows,
            "median_followup_months": h["median_followup_months"],
            "chic_count_sums_text_table": [sum(h["chic_count_text"]), sum(h["chic_count_table"])],
            "chic_labeled_high_risk_pct_from_text_and_table_counts":[rounded(100 * h["chic_count_text"][-1]/h["n"]),rounded(100*h["chic_count_table"][-1]/h["n"])],
            "cog_positive_control":[h["cog_count_table"][-1],rounded(100*h["cog_count_table"][-1]/h["n"])],
            "cindex_differences_abstract_vs_text_by_four_fields":[rounded(a-b) for a,b in zip(ci,ct)],
            "cindex_CHIC_minus_COG_DFS_abstract_body":[rounded(ci[1]-ci[3]),rounded(ct[1]-ct[3])]
        },
        "historical": {
            "siopel2_years_original_and_siopel4_context_panel":[s["siopel2_high_risk"][1],s["siopel4_context_panel_year_label_for_siopel2"]],
            "siopel2_printed_high_risk_pair":s["siopel4_context_panel_values"],
            "yuan_vs_later_china_total_n_and_endpoint_horizon":[s["yuan_all"][:2],t["all"][:2]],
            "siopel4_pretext_iv_transplant_positive_control":s["siopel4_pretext_iv_transplanted"]
        }
    }

if __name__ == "__main__":
    data = loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    print(dumps(compute(data), ensure_ascii=False, indent=2))
