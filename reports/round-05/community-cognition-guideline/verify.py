#!/usr/bin/env python3
"""Reproduce the printed aggregate-data audit. Python 3 standard library."""
import itertools
import json
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("cells.json").read_text(encoding="utf-8"))


def prop(x):
    return x / 100


def pct(x):
    return round(100 * x, 6)


def prediction(se, sp, prevalence):
    pos = se * prevalence
    neg = sp * (1 - prevalence)
    return pos / (pos + (1 - sp) * (1 - prevalence)), neg / (neg + (1 - se) * prevalence)


def from_ppv(se, sp, ppv):
    return ppv * (1 - sp) / (se * (1 - ppv) + ppv * (1 - sp))


def from_npv(se, sp, npv):
    return sp * (1 - npv) / (sp * (1 - npv) + npv * (1 - se))


def prevalence_range(formula, *printed):
    # Each whole-number percentage is allowed ±0.5 point, inclusive for a
    # conservative outer bound. The expressions are coordinatewise monotone.
    vals = [
        formula(*values)
        for values in itertools.product(*[(prop(p - 0.5), prop(p + 0.5)) for p in printed])
    ]
    return min(vals), max(vals)


def chin_audit():
    rows, bounds = [], []
    c = DATA["chin"]["counts"]
    p_mci = c["MCI"] / (c["normal"] + c["MCI"])
    p_all = (c["MCI"] + c["AD"]) / sum(c.values())
    for row in DATA["chin"]["MCI_vs_normal"]:
        se, sp = row["sensitivity_pct"], row["specificity_pct"]
        ppv, npv = row["ppv_pct"], row["npv_pct"]
        ppv_p = prevalence_range(from_ppv, se, sp, ppv)
        npv_p = prevalence_range(from_npv, se, sp, npv)
        bounds.extend([ppv_p, npv_p])
        mci = prediction(prop(se), prop(sp), p_mci)
        all_ci = prediction(prop(se), prop(sp), p_all)
        rows.append({
            "cutoff": row["cutoff"],
            "printed_ppv_npv_pct": [ppv, npv],
            "ppv_npv_at_MCI_prevalence_pct": list(map(pct, mci)),
            "ppv_npv_at_any_impairment_prevalence_pct": list(map(pct, all_ci)),
            "ppv_npv_at_any_impairment_prevalence_rounded_to_integer_pct": [
                round(100 * x) for x in all_ci
            ],
            "ppv_implied_prevalence_interval_pct": list(map(pct, ppv_p)),
            "npv_implied_prevalence_interval_pct": list(map(pct, npv_p)),
        })
    intersection = max(b[0] for b in bounds), min(b[1] for b in bounds)
    assert intersection[0] <= p_all <= intersection[1]
    assert not intersection[0] <= p_mci <= intersection[1]
    assert all(
        r["printed_ppv_npv_pct"] == r["ppv_npv_at_any_impairment_prevalence_rounded_to_integer_pct"]
        for r in rows
    )
    return {
        "MCI_vs_normal_prevalence_pct": pct(p_mci),
        "MCI_and_AD_vs_normal_prevalence_pct": pct(p_all),
        "implied_prevalence_intersection_pct": list(map(pct, intersection)),
        "rows": rows,
    }


def pang_audit():
    p = DATA["pang"]
    pfq = p["PFQ_first_step"]
    n = p["scenario_n"]
    num, denom = p["observed_prevalence_counts"]
    expected_cases = n * num / denom
    expected_non_cases = n - expected_cases
    first_se, first_sp = prop(pfq["sensitivity_pct"]), prop(pfq["specificity_pct"])
    mo_case = expected_cases * first_se
    mo_non_case = expected_non_cases * (1 - first_sp)
    rows = []
    for a, b in zip(p["single_stage"], p["second_stage_after_PFQ"]):
        assert a["test"] == b["test"]
        a_se, a_fp = prop(a["sensitivity_pct"]), prop(100 - a["specificity_pct"])
        b_se, b_fp = prop(b["sensitivity_pct"]), prop(100 - b["specificity_pct"])
        a_tps, b_tps = expected_cases * a_se, mo_case * b_se
        a_hours = n * a["duration_minutes"] / 60
        b_hours = n * pfq["duration_seconds"] / 3600 + (mo_case + mo_non_case) * b["duration_minutes"] / 60
        assert round(pfq["pictured_non_cases"] * a_fp) == a["printed_fp"]
        assert round(a["non_cases"] * a_fp) != a["printed_fp"]
        assert round(pfq["enter_second_step_true_positive"] * b_se) != b["printed_tp"]
        rows.append({
            "test": a["test"],
            "single_stage_fp_in_figure": a["printed_fp"],
            "single_stage_fp_using_its_own_figure_non_case_count": round(a["non_cases"] * a_fp, 6),
            "single_stage_fp_using_figure_3B_non_case_count": round(pfq["pictured_non_cases"] * a_fp, 6),
            "second_stage_tp_in_figure": b["printed_tp"],
            "second_stage_tp_using_its_own_figure_incoming_true_positives": round(
                pfq["enter_second_step_true_positive"] * b_se, 6
            ),
            "second_stage_fp_using_its_own_figure_incoming_false_positives": round(
                pfq["enter_second_step_false_positive"] * b_fp, 6
            ),
            "expected_tp_at_common_prevalence_single_then_staged": [round(a_tps, 6), round(b_tps, 6)],
            "initial_screening_hours_at_common_prevalence_single_then_staged": [
                round(a_hours, 6), round(b_hours, 6)
            ],
            "initial_screening_hours_per_expected_tp_at_common_prevalence_single_then_staged": [
                round(a_hours / a_tps, 6), round(b_hours / b_tps, 6)
            ],
        })
    mo = p["single_stage"][0]
    pm = p["second_stage_after_PFQ"][0]
    return {
        "rows": rows,
        "printed_MoCA_scenario_size": n,
        "printed_MoCA_second_stage_count": pfq["enter_second_step"],
        "MoCA_assessments_reduction_pct": pct(1 - pfq["enter_second_step"] / n),
        "initial_screening_time_reduction_pct_from_printed_hours": pct(1 - pm["printed_hours"] / mo["printed_hours"]),
        "further_assessments_reduction_pct_from_printed_totals": pct(
            1 - pm["printed_further_evaluation"] / mo["printed_further_evaluation"]
        ),
    }


print(json.dumps({"chin": chin_audit(), "pang": pang_audit()}, indent=2, ensure_ascii=False))
