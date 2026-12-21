"""R237 reproducibility check from published group counts and labels."""
from fractions import Fraction as Q
from math import erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist
import json


def half_up(x, scale):
    y = scale * x + Q(1, 2)
    return y.numerator // y.denominator


def exact_candidates(score, denominator):
    return [i for i in range(denominator + 1)
            if half_up(Q(i, denominator), 1000) == score]


def group_or(counters, population):
    gs_yes, gist_yes = counters
    gs_no, gist_no = [n - x for n, x in zip(population, counters)]
    x = Q(gist_yes * gs_no, gist_no * gs_yes)
    est = float(x)
    se = sqrt(sum(1 / i for i in [gist_yes, gist_no, gs_yes, gs_no]))
    z = NormalDist().inv_cdf(.975)
    g = log(est)
    return {"ratio_as_published_direction": [x.numerator, x.denominator], "OR": est,
            "Wald_CI": [exp(g - z * se), exp(g + z * se)],
            "Wald_P_two_sided": erfc(abs(g / se) / sqrt(2)),
            "GS_yes_no": [gs_yes, gs_no], "GST_yes_no": [gist_yes, gist_no]}


def audit(d):
    c, g, w = [d[k] for k in ("chen", "gu", "wang")]
    assert c["n_hospitals"] == 1
    assert c["training"] + c["test"] == sum(c["cohort"]) == 161
    assert all(a[0] >= 18 for a in c["age_groups"])
    ord_models = c["auc_order"]
    ranked = sorted(zip(c["test_auc_thousandths"], ord_models), reverse=True)
    assert ranked[0] == (912, "ET") and ranked[1] == (892, "KNN")
    assert c["comparator_test_auc_thousandths"] == w["test_auc_thousandths"] == 967
    exact_or = group_or(g["necrosis"], g["group_counts"])
    assert round(exact_or["OR"], 3) == g["necrosis_reported_OR"]
    assert [round(x, 3) for x in exact_or["Wald_CI"]] == g["necrosis_reported_CI"]
    assert round(exact_or["Wald_P_two_sided"], 3) == g["necrosis_reported_P"]
    control_or = group_or(g["peritumoral_infiltration"], g["group_counts"])
    assert control_or["OR"] == 1
    n1, n0 = g["group_counts"]
    controls = {}
    for label, se, sp, col in g["boundary_column_rate_data"]:
        tp = exact_candidates(se, n1)
        tn = exact_candidates(sp, n0)
        assert len(tp) == len(tn) == 1
        positive, negative = Q(tp[0], n1), Q(tn[0], n0)
        j = positive + negative - 1
        assert half_up(j, 1000) == col
        controls[label] = {"TP_TN":[tp[0],tn[0]], "recalculated_Se_Sp":[float(positive),float(negative)],
                           "recalculated_J":float(j), "published_J_compatible_three_decimals":col / 1000}
    assert len(controls) == 5
    return {
        "single_center_split": {"parent":sum(c["cohort"]), "train":c["training"], "test":c["test"],
                                "same_test_set_used_for_candidate_ranking": True,
                                "ranked_test_auc":[[label, value/1000] for value, label in ranked],
                                "top_margin_from_printed_values": (ranked[0][0] - ranked[1][0]) / 1000},
        "Gu_necrosis_label_matching_marginal_Wald_statistics": exact_or,
        "Gu_peritumoral_feature_negative_control": control_or,
        "Gu_five_table4_rows": controls,
        "independent_Wang_author_abstract_test_AUC": w["test_auc_thousandths"] / 1000
    }


if __name__ == "__main__":
    p = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(p.read_text(encoding="utf-8"))),
                     sort_keys=True, indent=2, ensure_ascii=False))
