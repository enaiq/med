"""Reproduce R235 from officially published aggregate counts only."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json


def half_up(x, scale):
    p = x * scale + Q(1, 2)
    return p.numerator // p.denominator


def category_margins(n, minima):
    for a in range(minima[0], n - sum(minima[1:]) + 1):
        for b in range(minima[1], n - a - minima[2] + 1):
            yield a, b, n - a - b


def macro_recall(diag, margins):
    return sum(Q(x, y) for x, y in zip(diag, margins)) / len(diag)


def matrix_rates(mat):
    tp, fn, fp, tn = mat
    return {"Se": float(Q(tp, tp + fn)), "Sp": float(Q(tn, tn + fp)),
            "Accuracy": float(Q(tp + tn, sum(mat))), "PPV": float(Q(tp, tp + fp))}


def audit(d):
    a = d["wang"]
    pool, train, test = [a[k] for k in ("overall", "training_labeled", "testing_labeled")]
    remaining = [x - y for x, y in zip(pool, test)]
    sum_printed_groups = [x + y for x, y in zip(train, test)]
    excess = [x - y for x, y in zip(sum_printed_groups, pool)]
    assert pool == train == [112, 34] and remaining == [78, 24] and excess == [34, 10]
    p, n = test
    cp, cn = a["test_report_correct"]
    classification_mat = [cp, p - cp, n - cn, cn]
    vals, scale = a["roc_se_sp"]["values"], a["roc_se_sp"]["scale"]
    roc_mat = []
    for tp, tn in product(range(p + 1), range(n + 1)):
        if [half_up(Q(tp, p), scale[0]), half_up(Q(tn, n), scale[1])] == vals:
            roc_mat.append([tp, p - tp, n - tn, tn])
    assert classification_mat == [34, 0, 4, 6] and roc_mat == [[31, 3, 0, 10]]

    b = d["xie"]
    n84 = b["testing"]
    assert b["training"] + n84 == sum(b["overall"]) == 280
    rows = b["rows"]
    assert b["methods_test_approx_ratio"] == rows["fusion"]["correct"]
    min_shared = [max(m) for m in zip(*(r["correct"] for r in rows.values()))]
    shared = list(category_margins(n84, min_shared))
    assert len(shared) == 105
    matches = {}
    for name, r in rows.items():
        assert half_up(Q(sum(r["correct"]), n84), 1000) == r["accuracy"]
        opts = [list(den) for den in shared if half_up(macro_recall(r["correct"], den), 1000) == r["recall"]]
        matches[name] = {"common_margin_macro_candidates": opts,
                         "accuracy_equals_micro_or_class_size_weighted_recall": float(Q(sum(r["correct"]), n84)),
                         "macro_recall_if_51_19_14": float(macro_recall(r["correct"], [51, 19, 14]))}
    assert matches["fusion"]["common_margin_macro_candidates"] == [[51, 19, 14]]
    assert [51, 19, 14] in matches["radiomics"]["common_margin_macro_candidates"]
    assert matches["clinical"]["common_margin_macro_candidates"] == []

    cli = rows["clinical"]
    cli_margins = list(category_margins(n84, cli["correct"]))
    vals = [(macro_recall(cli["correct"], m), m) for m in cli_margins]
    assert not [m for v, m in vals if half_up(v, 1000) == cli["recall"]]
    target = Q(cli["recall"], 1000)
    nearest, m = min(vals, key=lambda r: abs(r[0] - target))
    assert m == (40, 13, 31) and half_up(nearest, 1000) == 666

    w = d["citations"]["r19"]
    assert w["mri_specificity_xie"][0] == w["mri_specificity_wu"][0] == 90
    assert w["mri_specificity_xie"][1:] != w["mri_specificity_wu"][1:]
    assert w["mri_specificity_xie"][1] == w["ceus_specificity_wu"][1] == 78

    return {
        "binary": {
            "total_reported": sum(pool),
            "training_plus_test_reported": sum(sum_printed_groups),
            "training_plus_test_reported_counts": sum_printed_groups,
            "fixed_pool_disjoint_remaining_training": remaining,
            "formal_overlap_lower_bound_if_both_labeled_sets_in_fixed_pool": sum(excess),
            "complement_training_test_proportions": [float(Q(sum(remaining), sum(pool))), float(Q(sum(test), sum(pool)))],
            "default_reported_classification_matrix_TP_FN_FP_TN": classification_mat,
            "default_reported_classification_rates": matrix_rates(classification_mat),
            "separate_conditional_roc_matrix_TP_FN_FP_TN": roc_mat[0],
            "separate_conditional_roc_rates": matrix_rates(roc_mat[0])
        },
        "ternary": {
            "approximate_ratio_triplet_exactly_repeated_as_fusion_correct_count_triplet": b["methods_test_approx_ratio"],
            "common_possible_reference_margins_before_recall_filter": len(shared),
            "working_point_checks": matches,
            "clinical_closest_macro_when_only_own_diagonal_is_a_constraint": {"margins": list(m), "value": float(nearest)},
            "clinical_independent_margin_candidates": len(cli_margins)
        },
        "citation_mri_specificity": {"xie": w["mri_specificity_xie"], "wu": w["mri_specificity_wu"],
                                      "ceus_specificity_wu": w["ceus_specificity_wu"]}
    }


if __name__ == "__main__":
    p = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(p.read_text(encoding="utf-8"))),
                     sort_keys=True, indent=2, ensure_ascii=False))
