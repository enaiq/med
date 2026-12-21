#!/usr/bin/env python3
"""Reproduce the published aggregate integer and median constraints offline."""

import json
from fractions import Fraction as F
from pathlib import Path


def printed(x, shown, scale, decimals):
    """Nearest (half-up) comparison in exact arithmetic, including 100%."""
    step = F(1, 10**decimals)
    middle = F(shown)
    return middle - step / 2 <= F(x) * scale < middle + step / 2


def numerators(n, shown, rates):
    return [
        k for k in range(n + 1)
        if printed(F(k, n), shown, rates["scale"], rates["decimals"])
    ]


def vals(k, n):
    return {"fraction": f"{k}/{n}", "percent": f"{float(F(100 * k, n)):.9f}"}


def metrics(tp, fn, tn, fp):
    return {
        "TP": tp, "FN": fn, "TN": tn, "FP": fp,
        "sensitivity": vals(tp, tp + fn), "specificity": vals(tn, tn + fp),
        "PPV": vals(tp, tp + fp), "NPV": vals(tn, tn + fn),
        "accuracy": vals(tp + tn, tp + fn + tn + fp),
    }


def main():
    p = Path(__file__).resolve().parent / "aggregate-inputs.json"
    z = json.loads(p.read_text(encoding="utf-8"))
    q, c = z["studies"]

    qa, qb = [q["patients"][key] for key in ("ChRCC", "RO")]
    assert qa + qb == q["patients"]["total"]
    qr = q["published_rates"]
    hi = numerators(qa, qr["sensitivity"], qr)
    yn = numerators(qb, qr["specificity"], qr)
    alt = numerators(qb, qr["sensitivity"], qr)
    assert (hi, yn, alt) == ([25], [15], [])
    half_step = F(1, 2 * 10**q["display_decimals_for_marker"])
    max_c = F(q["median"]["ChRCC"]) + half_step
    max_r = F(q["median"]["RO"]) + half_step
    min_t = F(q["threshold"]) - half_step
    assert max_c < min_t and max_r < min_t
    # The lower central rank (n even), or central rank (n odd).
    at_least_low_c = (qa + 1) // 2
    at_least_low_r = (qb + 1) // 2
    max_tp_high = qa - at_least_low_c
    max_tn_low = qb - at_least_low_r
    assert (max_tp_high, max_tn_low) == (16, 7)

    ca, cb = [c["group_counts"][key] for key in ("ChRCC", "RO")]
    assert ca + cb == c["pair_total"]
    assert ca + cb + c["group_counts"]["angiomyolipoma_without_visible_fat"] == c["group_counts"]["total"]
    cr = c["published_rates"]
    ch_low = numerators(ca, cr["sensitivity"], cr)
    ro_high = numerators(cb, cr["specificity"], cr)
    ro_positive = numerators(cb, cr["sensitivity"], cr)
    ch_negative = numerators(ca, cr["specificity"], cr)
    assert (ch_low, ro_high, ro_positive, ch_negative) == ([], [], [30], [30])
    tp = ro_positive[0]
    tn = ch_negative[0]
    assert printed(F(tn, tn + cb - tp), cr["sensitivity"], 100, 1)
    assert printed(F(tp, tp + ca - tn), cr["specificity"], 100, 1)
    out = {
        "rounding": "one nearest rounding, half up, in printed units; exact fractions",
        "qian_2023": {
            "ChRCC_positive_candidate_TP": hi,
            "ChRCC_positive_candidate_TN": yn,
            "RO_positive_candidate_TP": alt,
            "high_value_positive_ChRCC_MaxSe": vals(max_tp_high, qa),
            "low_value_positive_ChRCC_MaxSp": vals(max_tn_low, qb),
            "excess_of_implied_counts": {"TP_high_value_positive": hi[0] - max_tp_high, "TN_low_value_positive": yn[0] - max_tn_low},
            "median_upper_display_limits_and_cut_lower_limit": [[str(max_c), str(max_r)], str(min_t)],
            "RO_sensitivity_adjacent_counts": [vals(11, qb), vals(12, qb)],
        },
        "zhou_2022": {
            "paper_direction_candidate_TP_TN": [ch_low, ro_high],
            "complementary_direction_candidate_TP_TN": [ro_positive, ch_negative],
            "RO_positive_arithmetic_candidate": metrics(tp, cb - tp, tn, ca - tn),
            "ChRCC_positive_arithmetic_candidate": metrics(tn, ca - tn, tp, cb - tp),
            "sensitivity_adjacent_counts_with_ChRCC_positive": [vals(35, ca), vals(36, ca)],
            "specificity_adjacent_counts_with_RO_negative": [vals(25, cb), vals(26, cb)],
        },
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
