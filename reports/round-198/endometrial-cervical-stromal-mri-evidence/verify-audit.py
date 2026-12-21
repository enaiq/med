#!/usr/bin/env python3
"""Reproduce published aggregate CSI diagnostics; standard library only."""
import json
from fractions import Fraction
from math import comb, erfc, sqrt
from pathlib import Path


def display_step(s):
    return Fraction(1, 10 ** len(s.partition(".")[2]))


def pct(x, n):
    return 100 * Fraction(x, n)


def rounding_match(value_pct, printed):
    return abs(value_pct - Fraction(printed)) <= display_step(printed) / 2


def num(x):
    return round(float(x), 10)


def fractions(c):
    a, b, d, f = (c[k] for k in ("TP", "FN", "TN", "FP"))
    return {
        "sensitivity": (a, a + b),
        "specificity": (d, d + f),
        "accuracy": (a + d, a + b + d + f),
        "ppv": (a, a + f),
        "npv": (d, b + d),
    }


def reconcile_2019(published):
    n = published["n"]
    p = published["printed"]
    options = []
    for pos in range(1, n):
        neg = n - pos
        for tp in range(pos + 1):
            fn = pos - tp
            if not rounding_match(pct(tp, pos), p["sensitivity_pct"]):
                continue
            for tn in range(neg + 1):
                fp = neg - tn
                if (rounding_match(pct(tn, neg), p["specificity_pct"])
                        and rounding_match(pct(tp + tn, n), p["accuracy_pct"])):
                    options.append((tp, fn, tn, fp))
    assert options == [(13, 17, 211, 7)]
    tp, fn, tn, fp = options[0]
    c = dict(zip(("TP", "FN", "TN", "FP"), options[0]))
    pos = tp + fn
    neg = tn + fp
    assert rounding_match(pct(fn, pos), p["false_negative_pct"])
    assert rounding_match(pct(fp, neg), p["false_positive_pct"])
    po = Fraction(tp + tn, n)
    pe = Fraction((tp + fp) * pos + (tn + fn) * neg, n * n)
    kappa = (po - pe) / (1 - pe)
    return {
        "compatible_unweighted_same_sample_matrices": len(options),
        "conditional_counts": c,
        "empirical_prevalence_pct_conditional": num(pct(pos, n)),
        "printed_kappa": p["kappa"],
        "po": num(po),
        "pe": num(pe),
        "unweighted_cohen_kappa": num(kappa),
        "unweighted_cohen_kappa_exact_fraction": str(kappa),
        "absolute_difference_in_kappa": num(Fraction(p["kappa"]) - kappa),
        "nondiagnostic_all_negative_reference_pct": num(pct(neg, n)),
        "classifier_accuracy_gain_over_all_negative_pp": num(pct(tp + tn - neg, n)),
        "expected_pct_from_matrix": {k: num(pct(*v)) for k, v in fractions(c).items()},
        "false_negative_count_per_pathology_positive": [fn, pos],
    }


def exact_mcnemar(b, c):
    n = b + c
    return min(Fraction(1), Fraction(2 * sum(comb(n, k) for k in range(min(b, c) + 1)), 2 ** n))


def test_range(n, x, y):
    low, high = max(0, x + y - n), min(x, y)
    vals, corr, uncorr, ds = [], [], [], []
    for z in range(low, high + 1):
        b, c = x - z, y - z
        d = b + c
        ds.append(d)
        vals.append(exact_mcnemar(b, c))
        corr.append(erfc(max(0, abs(b-c)-1) / sqrt(2 * d)) if d else 1.0)
        uncorr.append(erfc(abs(b-c) / sqrt(2 * d)) if d else 1.0)
    return {
        "shared_correct_possible_inclusive": [low, high],
        "compatible_pairing_tables": high - low + 1,
        "discordant_pair_count_min_max": [min(ds), max(ds)],
        "exact_two_sided_p_min_max": [num(min(vals)), num(max(vals))],
        "continuity_corrected_chi_square_p_min_max": [num(min(corr)), num(max(corr))],
        "uncorrected_chi_square_p_min_max": [num(min(uncorr)), num(max(uncorr))],
    }


def reconcile_2024(l):
    table2, table3 = l["table2"], l["table3"]
    a, d = table2["arterial"], table2["delayed"]
    for row in (a, d):
        assert row["TP"] + row["FN"] == l["pathology_positive"]
        assert row["TN"] + row["FP"] == l["pathology_negative"]
        assert sum(row.values()) == l["n"]
    checks = {}
    for phase, cells in table2.items():
        items = {}
        for k, expected in fractions(cells).items():
            printed = table3[phase][k]
            printed_fraction = tuple(printed["fraction"])
            items[k] = {
                "printed_fraction": list(printed_fraction),
                "printed_pct": printed["pct"],
                "published_fraction_value_pct": num(pct(*printed_fraction)),
                "recomputed_fraction": list(expected),
                "recomputed_pct": num(pct(*expected)),
                "exact_fraction_match": expected == printed_fraction,
                "compatible_with_published_pct_to_displayed_precision": rounding_match(pct(*expected), printed["pct"]),
            }
        checks[phase] = items
    assert [k for k, v in checks["delayed"].items() if not v["exact_fraction_match"]] == ["npv"]
    assert [k for k, v in checks["delayed"].items() if not v["compatible_with_published_pct_to_displayed_precision"]] == ["sensitivity"]
    assert all(v["exact_fraction_match"] and v["compatible_with_published_pct_to_displayed_precision"]
               for v in checks["arterial"].values())
    assert table3["arterial"]["npv"]["fraction"] == table3["delayed"]["npv"]["fraction"]
    sen, spe = test_range(l["pathology_positive"], a["TP"], d["TP"]), test_range(l["pathology_negative"], a["TN"], d["TN"])
    assert sen["exact_two_sided_p_min_max"][0] == 0.25
    assert sen["exact_two_sided_p_min_max"][1] < 0.995
    assert spe["exact_two_sided_p_min_max"] == [1.0, 1.0]
    return {"five_rate_checks": checks,
            "printed_mcnemar_p": [table3["test"][k] for k in ("sensitivity_p_printed", "specificity_p_printed")],
            "paired_sensitivity_test": sen, "paired_specificity_test": spe}


def closure_positive_control(r):
    a, b = r["standalone"].values()
    p, n = r["pathology_positive"], r["pathology_negative"]
    both_tp, both_fp = r["shared_true_positive"], r["shared_false_positive"]
    assert p+n == r["n"]
    any_tp, any_fp = a["TP"]+b["TP"]-both_tp, a["FP"]+b["FP"]-both_fp
    union = {"TP":any_tp, "FN":p-any_tp, "FP":any_fp}
    intersection = {"TP":both_tp, "FN":p-both_tp, "FP":both_fp}
    assert r["published_combinations"] == {"any_positive":union, "both_positive":intersection}
    return {
       "any_positive": {**union, "TN":n-any_fp},
       "both_positive": {**intersection, "TN":n-both_fp},
       "shares_given_directly": {"tp":both_tp, "fp":both_fp},
    }


def main():
    data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    res = {
        "liu_2019": reconcile_2019(data["liu_2019"]),
        "liu_2024": reconcile_2024(data["liu_2024"]),
        "fujian_csi_positive_control": closure_positive_control(data["fujian_csi_positive_control"]),
    }
    print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
