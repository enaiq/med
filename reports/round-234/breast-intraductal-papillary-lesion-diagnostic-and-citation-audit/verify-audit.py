"""Reproduce R234 solely from its published, group-level inputs (Python stdlib)."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from pathlib import Path
import json


def rounded_percent_tenth(k, n):
    value = Q(1000 * k, n) + Q(1, 2)
    return value.numerator // value.denominator


def grid(sensitivity, specificity, positives, negatives):
    tp = [i for i in range(positives + 1)
          if rounded_percent_tenth(i, positives) == sensitivity]
    tn = [i for i in range(negatives + 1)
          if rounded_percent_tenth(i, negatives) == specificity]
    # (TP, FN, FP, TN)
    return [[i, positives - i, negatives - j, j] for i, j in product(tp, tn)]


def fisher_freeman_halton(benign, adverse):
    cols = [b + a for b, a in zip(benign, adverse)]
    n_adverse = sum(adverse)
    denom = comb(sum(cols), n_adverse)
    observed = prod(comb(c, a) for c, a in zip(cols, adverse))
    favorable = 0
    weight_sum = 0
    for row in product(*(range(min(c, n_adverse) + 1) for c in cols)):
        if sum(row) != n_adverse:
            continue
        w = prod(comb(c, x) for c, x in zip(cols, row))
        weight_sum += w
        if w <= observed:
            favorable += w
    assert weight_sum == denom
    return Q(favorable, denom)


def group(d):
    b_row = d["four_category_benign"]
    total = d["four_category_total"]
    a_row = [n - b for n, b in zip(total, b_row)]
    path = d["final_pathology"]
    b, a = path["benign"], path["atypical"] + path["malignant"]
    assert sum(b_row) == b and sum(a_row) == a
    assert a_row[2] >= d["category_4c_strict_malignant"]
    b4, a4 = b_row[1], a_row[1]
    low = d["downgrade"]
    lo_b, lo_a = low["benign"], low["all"] - low["benign"]
    assert 0 <= lo_b <= b4 and 0 <= lo_a <= a4
    tp, fn, fp, tn = a4 - lo_a, lo_a, b4 - lo_b, lo_b
    f_n, denominator_fn = low["printed_FN"]
    f_p, denominator_fp = low["printed_FP"]
    all_low_fns = list(range(max(0, low["all"] - b4), min(a4, low["all"]) + 1))
    all_low_fps = [b4 - (low["all"] - x) for x in all_low_fns]
    assert min(all_low_fps) == max(0, b4 - low["all"])
    return {
        "ages": d["ages"], "n_people": d["n_people"], "n_lesions": b + a,
        "grouped_four_categories_benign_adverse": [b_row, a_row],
        "category_P_printed": d["p_category_printed"],
        "category_P_conditional_two_row_probability_ordering": round(float(fisher_freeman_halton(b_row, a_row)), 12),
        "category_4c_ratio_strictly_malignant": float(Q(d["category_4c_strict_malignant"], path["malignant"])),
        "category_4b": {
            "benign_adverse": [b4, a4], "downgrade": low,
            "adverse_positive_matrix": [tp, fn, fp, tn],
            "benign_positive_matrix": [tn, fp, fn, tp],
            "adverse_positive_FNR_and_FPR": [[fn, a4], [fp, b4]],
            "benign_positive_FNR_and_FPR": [[fp, b4], [fn, a4]],
            "adverse_positive_minimum_FP_using_only_total_downgraded": min(all_low_fps),
            "possible_FNs_if_only_total_known": all_low_fns,
            "possible_FPs_if_only_total_known": all_low_fps,
            "implied_downgrades_from_printed_numerators_if_adverse_positive": b4 - f_p + f_n,
            "implied_downgrades_from_printed_numerators_if_benign_positive": b4 - f_n + f_p,
            "printed_denominators_match_adverse_positive": [denominator_fn, denominator_fp] == [a4, b4],
            "printed_denominators_match_benign_positive": [denominator_fn, denominator_fp] == [b4, a4],
        },
        "same_rate_columns_as_printed": {
            label: {
                "benign_positive": grid(se, sp, b, a),
                "adverse_positive": grid(se, sp, a, b)
            }
            for label, (se, sp) in d["table4_tenths_percent"].items()
        }
    }


def audit(a):
    studies = a["studies"]
    cn, kr = [group(studies[k]) for k in ("middle_china", "korea")]
    d_cn, d_kr = cn["category_4b"], kr["category_4b"]
    for d, expected in ((d_cn, [3, 6, 8]), (d_kr, [8, 9, 13])):
        assert [d["adverse_positive_minimum_FP_using_only_total_downgraded"],
                d["implied_downgrades_from_printed_numerators_if_adverse_positive"],
                d["implied_downgrades_from_printed_numerators_if_benign_positive"]] == expected
        assert d["downgrade"]["printed_FP"][0] < expected[0]
        assert d["downgrade"]["all"] not in expected[1:]
    assert d_cn["adverse_positive_FNR_and_FPR"] == [[0, 6], [3, 7]]
    assert d_kr["adverse_positive_FNR_and_FPR"] == [[0, 5], [8, 11]]
    assert d_cn["printed_denominators_match_benign_positive"]
    assert d_kr["printed_denominators_match_adverse_positive"]
    expected_cn = {"Emean": [[38, 8, 3, 9]], "SD": [[25, 21, 2, 10]], "Ratio": [[42, 4, 6, 6]]}
    for label, pair in cn["same_rate_columns_as_printed"].items():
        assert pair["benign_positive"] == expected_cn[label] and pair["adverse_positive"] == []
    assert kr["same_rate_columns_as_printed"]["Emean"] == {
        "benign_positive": [], "adverse_positive": [[15, 3, 24, 37]]}
    assert round(cn["category_P_conditional_two_row_probability_ordering"], 3) == .002
    fingerprint = {}
    d1, d2 = studies["middle_china"], studies["korea"]
    for i, c in enumerate(a["category_order"]):
        x = [d1[k][i] for k in ("four_category_total", "four_category_benign")]
        y = [d2[k][i] for k in ("four_category_total", "four_category_benign")]
        if x == y:
            fingerprint[c] = x
    assert fingerprint == {"4C": [5, 2], "5": [1, 1]}
    assert cn["category_4c_ratio_strictly_malignant"] == kr["category_4c_ratio_strictly_malignant"] == .5
    assert cn["category_P_printed"] == kr["category_P_printed"] == ".002"

    n = studies["cite_control"]
    p = studies["pumch"]
    broad_rates = [float(Q(c, k)) for c, k in zip(n["correct"] + [sum(n["correct"])],
                                                n["n"] + [sum(n["n"])])]
    assert [rounded_percent_tenth(c, k) for c, k in zip(n["correct"] + [sum(n["correct"])],
                                                       n["n"] + [sum(n["n"])])] == [773, 886, 842]
    assert p["parent_lesions"] == sum(p["parent_pathology"]) == 2844
    assert p["ipn_lesions"] == sum(p["ipn_pathology"]) == 160
    assert [rounded_percent_tenth(c, p["ipn_lesions"]) for c in p["two_modality_detected"]] == [881, 456]
    return {
        "matrix_order": a["matrix_order"],
        "middle_china": cn, "korea": kr,
        "positionwise_equal_total_benign_pairs": fingerprint,
        "common_p_category_printed": cn["category_P_printed"],
        "broad_nodule_control_swe_Se_Sp_Acc": broad_rates,
        "registered_cohort_control": {
            "registry": p["registration"], "people_lesions_parent": [p["parent_people"], p["parent_lesions"]],
            "people_lesions_ipn": [p["ipn_people"], p["ipn_lesions"]],
            "lesion_detection_rates": [float(Q(c, p["ipn_lesions"])) for c in p["two_modality_detected"]]}}


if __name__ == "__main__":
    inputs = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(inputs.read_text(encoding="utf-8"))),
                     sort_keys=True, indent=2, ensure_ascii=False))
