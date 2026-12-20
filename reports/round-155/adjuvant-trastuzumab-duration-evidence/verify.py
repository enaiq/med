#!/usr/bin/env python3
"""Recompute R155 from published aggregate numbers using the standard library."""
import json
import math
from pathlib import Path
from statistics import NormalDist

normal = NormalDist()

def interval_from_opposite_contrast(point, bounds):
    return [1 / point, 1 / bounds[1], 1 / bounds[0]]

def log_ci_implied_se(bounds, level):
    return math.log(bounds[1] / bounds[0]) / (2 * normal.inv_cdf((1 + level) / 2))

def rounded_log_symmetric_window(point, bounds, digits=2):
    h = 0.5 * 10**(-digits)
    point_window = [point - h, point + h]
    center_window = [math.sqrt((bounds[0] - h) * (bounds[1] - h)),
                     math.sqrt((bounds[0] + h) * (bounds[1] + h))]
    overlap = max(center_window[0], point_window[0]) <= min(center_window[1], point_window[1])
    return {"printed_point_window": point_window, "geometric_center_window": center_window,
            "intersection": overlap}

def main():
    d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    a, b, c, h, ph = (d[k] for k in ("katherine", "hera", "persephone", "horg", "phare"))
    early, final, review, cn = (c[k] for k in ("meeting_2018", "article_2019",
                                               "barron_commentary_2019", "zheng_commentary_2019"))
    def margin(s):
        return math.log(s - c["difference_margin_four_year_dfs"]) / math.log(s)
    assert a["experimental"] != a["cn_trial_sentence_drug"] == a["control"]
    assert h["corrigendum_randomized"] - sum(h["formal_preanalysis_exclusions"]) == sum(h["eligible_short_long"]) == h["corrigendum_eligible"]
    assert ph["analysis_each"] * 2 == ph["analysis"]
    assert sum(final["dfs_events"]) == 512
    assert round(margin(early["four_year_control_dfs_rounded"]), 2) == early["hr_upper_margin"]
    assert round(margin(final["four_year_dfs"][1]), 2) == final["hr_upper_margin"]
    assert early["upper_one_sided_95"] < early["hr_upper_margin"]
    assert final["ci"][1] < final["hr_upper_margin"]
    assert ph["ci95"][0] < ph["fixed_hr_upper"] < ph["ci95"][1]
    assert review["ci"] == final["ci"] and review["hr"] == final["hr"]
    assert review["table_and_prose_confidence_level"] != final["confidence_level"]
    assert review["table_comparison"] == c["comparison"] != review["prose_comparison"]
    assert early["median_follow_years"] != cn["metrics_follow_years"] == final["median_follow_years"]
    se_persephone = log_ci_implied_se(final["ci"], final["confidence_level"])
    half95 = normal.inv_cdf(.975) * se_persephone
    approx_95 = [math.exp(math.log(final["hr"]) + q * half95) for q in [-1, 1]]
    horg_window = rounded_log_symmetric_window(h["dfs_hr"], h["dfs_ci95"], h["original_point_round_precision"])
    phare_window = rounded_log_symmetric_window(ph["hr"], ph["ci95"])
    persephone_window = rounded_log_symmetric_window(final["hr"], final["ci"])
    assert not horg_window["intersection"] and phare_window["intersection"] and persephone_window["intersection"]
    hr_low = horg_window["printed_point_window"][0]
    assert hr_low > h["hr_upper_margin"] + 0.005
    horg_se = log_ci_implied_se(h["dfs_ci95"], .95)
    horg_normal_margin_p = normal.cdf(math.log(h["dfs_hr"] / h["hr_upper_margin"]) / horg_se)
    assert horg_normal_margin_p > .5 > h["nihr_p"]
    out = {
      "git_pin": d["fixed_commit"],
      "katherine": {
          "effect_assignment": [a["experimental"], a["control"]],
          "relative_hazard_reduction": 1 - a["hr"],
          "reciprocal_if_reversed": interval_from_opposite_contrast(a["hr"], a["ci95"]),
          "three_year_iDFS_difference_pp": 100 * (a["three_year_iDFS"][0] - a["three_year_iDFS"][1]),
          "unadjusted_event_fractions": [k / n for k, n in zip(a["events"], a["randomized"])]},
      "hera": {"crossover_fraction": b["crossover"]/b["observation_randomized"],
          "clock": b["crossover_clock"], "median_months": b["median_months"],
          "selective_comparison": b["selective_crossover_comparison"],
          "selection_hr_ci": [b["selective_dfs_hr_adjusted"], b["selective_dfs_ci95"]],
          "separate_ITT_hr_ci": [b["randomized_dfs_hr"], b["randomized_dfs_ci95"]]},
      "persephone": {
          "ASCO_and_Lancet_event_counts": [early["dfs_events"], sum(final["dfs_events"])],
          "ASCO_and_Lancet_median_follow_years": [early["median_follow_years"], final["median_follow_years"]],
          "approx_derived_HR_margins": [margin(early["four_year_control_dfs_rounded"]), margin(final["four_year_dfs"][1])],
          "published_ci_level": final["confidence_level"],
          "commentary_ci_level": review["table_and_prose_confidence_level"],
          "long_versus_short_reciprocal_at_published_90pct": interval_from_opposite_contrast(final["hr"], final["ci"]),
          "ordinary_log_wald_approx_95_at_same_width": approx_95,
          "log_center_positive_control": persephone_window},
      "phare": {"randomized": ph["randomized"], "analysis": ph["analysis"],
          "DFS_events": sum(ph["events_short_long"]),
          "event_fractions_short_long": [k / ph["analysis_each"] for k in ph["events_short_long"]],
          "log_center_positive_control": phare_window},
      "horg": {
          "randomized_minus_two_exclusion_classes": h["corrigendum_randomized"] - sum(h["formal_preanalysis_exclusions"]),
          "disease_relapse_fractions_short_long": [k/n for k,n in zip(h["disease_relapses_short_long"],h["eligible_short_long"])],
          "published_HR_and_CI": [h["dfs_hr"],h["dfs_ci95"]],
          "log_center_feasibility": horg_window,
          "noninferiority_null_boundary": h["hr_upper_margin"],
          "minimum_displayed_point": hr_low,
          "nominal_standard_left_tailed_normal_p_using_CI_width": horg_normal_margin_p,
          "standard_left_tailed_normal_p_gt_half_regardless_of_SE": hr_low > h["hr_upper_margin"],
          "published_original_results_p_without_noninferiority_label": h["dfs_p_in_original_results"],
          "nihr_printed_p_with_noninferiority_label": h["nihr_p"],
          "separate_corrigendum_OS_HR_CI_P": [h["corrected_separate_os_hr"],h["corrected_separate_os_ci95"],h["corrected_separate_os_p"]]}
    }
    print(json.dumps(out, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
