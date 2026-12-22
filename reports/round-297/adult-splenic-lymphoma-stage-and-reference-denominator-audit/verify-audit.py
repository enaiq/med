"""Recalculate published aggregate fractions and compare exact rounding windows."""
import json
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path


def pct(n, d, places=2):
    return str((Decimal(n) * 100 / Decimal(d)).quantize(
        Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))


def close_stage(stage, n):
    mid = Fraction(stage["printed_percent"]) / 100
    half_unit = Fraction(1, 20000)
    lo, hi = mid - half_unit, mid + half_unit
    candidates, fixed_n, below, above = [], [], [], []
    for d in range(1, n + 1):
        for k in range(d + 1):
            v = Fraction(k, d)
            if lo <= v < hi:
                candidates.append([k, d])
                if k == stage["n"]:
                    fixed_n.append([k, d])
            elif v < lo:
                below.append((v, k, d))
            else:
                above.append((v, k, d))
    _, lower_k, lower_d = max(below)
    _, upper_k, upper_d = min(above)
    return {
        "full_pool_percent": pct(stage["n"], n),
        "fixed_printed_numerator_candidates": fixed_n,
        "any_candidates_through_n": candidates,
        "tested_pairs": sum(d + 1 for d in range(1, n + 1)),
        "closest_below": [lower_k, lower_d, pct(lower_k, lower_d, 4)],
        "closest_above": [upper_k, upper_d, pct(upper_k, upper_d, 4)]
    }


def calculate(x):
    z, p, r = (x[k] for k in ("zju", "cams", "rini"))
    zh = z["abstract_subtype_summary"]
    groups = [zh["indolent_listed"], zh["aggressive_listed"]]
    assert [sum(g) for g in groups] == [
        zh["printed_indolent_total"], zh["printed_aggressive_total"]]
    assert sum(sum(g) for g in groups) == z["n"]
    assert zh["dlbcl"] in groups[1]
    stage = close_stage(z["late_stage"], z["n"])
    assert not stage["any_candidates_through_n"] and not stage["fixed_printed_numerator_candidates"]
    control = {k: pct(v["n"], z["n"]) for k, v in z["controls"].items()}
    assert all(control[k] == v["printed_percent"] for k, v in z["controls"].items())
    assert p["all_published_psl"] and sum(p["ahmann_stages"]) == p["n"]
    tp, fp = r["ct_true_positives"], r["ct_false_positives"]
    fn = r["with_splenic_involvement"] - tp
    tn = r["without_splenic_involvement"] - fp
    assert tp + tn + fp + fn == r["n"]
    assert pct(p["imaging_suggested"], p["n"], 0) == p["reported_integer_percent"]
    assert pct(tp + tn, r["n"], 0) == r["reported_integer_percent"]
    return {
        "zju_current_stage_field": stage,
        "zju_same_pool_controls_percent": control,
        "zju_abstract": {
            "printed_type_count": zh["printed_types"],
            "listed_entries_by_group": [len(g) for g in groups],
            "listed_entries_total": sum(len(g) for g in groups),
            "summed_counts_by_group": [sum(g) for g in groups],
            "summed_count_total": sum(sum(g) for g in groups)},
        "cams_group": {
            "ahmann_stage_counts_sum": sum(p["ahmann_stages"]),
            "dlbcl_yes_of_all_printed_psl": [p["dlbcl"], p["n"]],
            "imaging_suggested_n_over_selected_psl": [p["imaging_suggested"], p["n"]],
            "imaging_suggested_percent": pct(p["imaging_suggested"], p["n"], 1)},
        "rini_reference_15": {
            "ct_aggregate_cells": {"tp": tp, "tn": tn, "fp": fp, "fn": fn},
            "ct_overall_accuracy_n_over_n": [tp + tn, r["n"]],
            "ct_overall_accuracy_percent": pct(tp + tn, r["n"], 1)}
    }


if __name__ == "__main__":
    inputs = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    print(json.dumps(calculate(inputs), ensure_ascii=False, indent=2))
