#!/usr/bin/env python3
"""Recalculate only the numerical relationships stated in the public aggregate audit."""
import json
from decimal import Decimal
from fractions import Fraction
from argparse import ArgumentParser
from pathlib import Path


def shares(n, shown):
    """Possible integer numerators for printed percentage [value, decimal places]."""
    s, places = shown
    target = Fraction(Decimal(s))
    step = Fraction(1, 2 * 10**places)
    return [k for k in range(n + 1) if target - step <= Fraction(100 * k, n) < target + step]


def pc(k, n):
    return round(100 * k / n, 8)


def run(d):
    s = d["scorpion"]
    r = d["trust"]
    pc_solutions = [shares(n, p) for n, p in zip(s["operated"], s["domestic_r0_pct"])]
    trust_cases = [shares(n, p) for n, p in zip(r["eligible_randomized"], r["all_randomized_r0_pct"])]
    two_sets = [
        [[k, j] for k in trust_cases[i] for j in range(max(k, 1), n + 1)
         if k in shares(j, r["all_operated_r0_pct"][i])]
        for i, n in enumerate(r["eligible_randomized"])
    ]
    death_cases = [shares(n, p) for n, p in zip(r["eligible_randomized"], r["post_death_percent"])]
    po, u, j = d["pooled"], d["surova"], d["jcog"]
    assert pc_solutions == [[], [57]]
    assert s["asco_first_pfs"] == s["os"][:3]
    assert s["asco_table_pfs"] == s["pfs"][:3]
    assert po["asco_label_years"]["eortc"] == po["native_median_followup_years"]["pool"]
    assert sum(po["pooled_input_counts"]) == sum(po["upfront_nact_alloc"])
    assert trust_cases[0] == [213] and two_sets[0] == [] and [246, 321] in two_sets[1]
    assert death_cases == [[], []]
    assert [float(pair[0]) for pair in r["post_death_percent"]] == r["median_OS_months"]
    assert u["body_collected"] == sum(u["body_arms"])
    assert u["retained"] == sum(u["retained_arms"]) == u["body_collected"] - u["body_exclusions"]
    assert u["caption_accrual"] - u["body_collected"] == 68
    return {
      "scorpion": {
        "total_operated": sum(s["operated"]),
        "total_r0": sum(s["r0"]),
        "total_r0_pct": pc(sum(s["r0"]), sum(s["operated"])),
        "operated_r0_pct": [pc(*v) for v in zip(s["r0"], s["operated"])],
        "randomized_denominator_r0_pct": [pc(*v) for v in zip(s["r0"], s["randomized"])],
        "domestic_print_R0_integer_solutions": pc_solutions,
        "severity_event_pct": [pc(*v) for v in zip(s["events"], s["all_complication_events"])],
        "affected_people_pct": [pc(*v) for v in zip(s["affected_people"], s["operated"])],
        "asco_prose_PFS_equals_article_OS": s["asco_first_pfs"] == s["os"][:3],
        "asco_table_PFS_equals_article_PFS": s["asco_table_pfs"] == s["pfs"][:3],
      },
      "pooled": {
        "total": sum(po["pooled_input_counts"]),
        "arms_total": sum(po["upfront_nact_alloc"]),
        "four_trial_summary_total": po["asco_four_trial_total"],
        "asco_EORTC_label_equals_pooled_followup": po["asco_label_years"]["eortc"] == po["native_median_followup_years"]["pool"],
        "actual_EORTC_year_minus_asco_label_year": round(po["native_median_followup_years"]["eortc"] - po["asco_label_years"]["eortc"], 8),
      },
      "jcog": {"os_ci_upper_minus_margin": round(j["os"][2] - j["margin"], 8), "article_CI_level": j["interval_level"], "asco_CI_label": d["asco_jcog_interval_label"]},
      "trust": {
        "total_eligible_randomized": sum(r["eligible_randomized"]),
        "R0_randomized_numerators": trust_cases,
        "joint_R0_solution_count_by_arm": [len(v) for v in two_sets],
        "joint_R0_numerator_operated_denominator": two_sets,
        "conditional_PCS_neighbors_of_62_9_pct": {"338": pc(213, 338), "339": pc(213, 339)},
        "death_integer_numerators_if_raw_arm_proportion": death_cases,
        "main_conference_OS_medians_equal_professional_news_death_pct_numeric": True,
      },
      "surova": {
        "body_collected_from_group_totals": sum(u["body_arms"]),
        "analysed_from_group_totals": sum(u["retained_arms"]),
        "caption_implied_excluded": u["caption_accrual"] - u["retained"],
        "caption_body_difference": u["caption_accrual"] - u["body_collected"],
      }
    }


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--source-values", type=Path, default=Path(__file__).parent / "source-values.json")
    a = p.parse_args()
    out = run(json.loads(a.source_values.read_text(encoding="utf-8")))
    print(json.dumps(out, indent=2, sort_keys=True))
