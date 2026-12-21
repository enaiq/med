#!/usr/bin/env python3
"""Recompute printed aggregate diagnostic quantities, without external data."""
import json
from fractions import Fraction
from pathlib import Path

def printed_pct(k, n, shown):
    """Test whether one ordinary half-up rounding yields the printed percent."""
    if n <= 0:
        return False
    decimals = len(shown.partition(".")[2])
    scale = 10 ** decimals
    q = Fraction(shown)
    point = Fraction(100 * k, n)
    half = Fraction(1, 2 * scale)
    return q - half <= point < q + half

def ratios(tp, fn, tn, fp):
    return {"sensitivity": (tp, tp + fn), "specificity": (tn, tn + fp),
            "ppv": (tp, tp + fp), "npv": (tn, tn + fn),
            "accuracy": (tp + tn, tp + fn + tn + fp)}

def show_ratio(k, n):
    return {"numerator": k, "denominator": n, "percent": float(Fraction(100 * k, n))}

def audit(data):
    h = data["huang_2025"]
    pos = h["reference_fnh"]
    neg = h["n_patients"] - pos
    all_other = sum(h["other_categories"].values())
    possible = []
    one_by_one = dict.fromkeys(h["mri_printed_percent"], 0)
    for tp in range(pos + 1):
        for tn in range(neg + 1):
            fn, fp = pos - tp, neg - tn
            values = ratios(tp, fn, tn, fp)
            matches = {key: printed_pct(*values[key], shown)
                       for key, shown in h["mri_printed_percent"].items()}
            for key, found in matches.items():
                one_by_one[key] += found
            if all(matches.values()):
                possible.append({"tp": tp, "fn": fn, "tn": tn, "fp": fp,
                                 "rates": {key: show_ratio(*v) for key, v in values.items()}})
    a = data["zhang_2021_positive_control"]
    n = a["n_target_lesions"]
    patterns = [{**show_ratio(k, n), "printed_percent": v,
                 "matches": printed_pct(k, n, v)}
                for k, v in zip(a["arterial_pattern_counts"], a["arterial_pattern_percent"])]
    controls = [{"label": v["label"], **show_ratio(v["k"], v["n"]),
                 "printed_percent": v["published"],
                 "matches": printed_pct(v["k"], v["n"], v["published"])}
                for v in a["additional_observed"]]
    return {"huang_2025": {"reference_fnh": pos, "remainder": neg,
                           "three_other_categories_total": all_other,
                           "all_combinations_examined": (pos + 1) * (neg + 1),
                           "counts_matching_each_metric_independently": one_by_one,
                           "matrices_matching_all_five_metrics": possible},
            "zhang_2021_positive_control": {"arterial_pattern_total": sum(a["arterial_pattern_counts"]),
                                            "arterial_patterns": patterns,
                                            "additional_published_rates": controls}}

if __name__ == "__main__":
    file = Path(__file__).with_name("aggregate-inputs.json")
    print(json.dumps(audit(json.loads(file.read_text(encoding="utf-8"))),
                     ensure_ascii=False, indent=2))
