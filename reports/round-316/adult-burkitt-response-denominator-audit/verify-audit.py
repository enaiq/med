from fractions import Fraction
import json
from math import erfc, sqrt
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def in_printed_pct(numerator, denominator, pct_tenths):
    center = Fraction(pct_tenths, 1000)
    half = Fraction(1, 2000)
    return center - half <= Fraction(numerator, denominator) < center + half

def candidates(max_denom, pct_tenths):
    return [
        [x, n]
        for n in range(1, max_denom + 1)
        for x in range(n + 1)
        if in_printed_pct(x, n, pct_tenths)
    ]

def ordinary_two_sided_pearson(pos_h, n_h, pos_l, n_l):
    a, b, c, d = pos_h, n_h - pos_h, pos_l, n_l - pos_l
    n = n_h + n_l
    stat = Fraction(n * (a * d - b * c) ** 2, n_h * n_l * (a + c) * (b + d))
    p = erfc(sqrt(float(stat) / 2))
    return float(stat), p

total = d["study"]["published_adult_cohort_total"]
low = d["study"]["printed_low_group_n"]
high = total - low
rates = d["printed_complete_response_pct_tenths"]
h, l = candidates(high, rates["high"]), candidates(low, rates["low"])
gap = Fraction(1, 2000)
center = Fraction(d["printed_between_group_p_thousandths"], 1000)
pair_results = []
for a, n_h in h:
    for c, n_l in l:
        stat, p = ordinary_two_sided_pearson(a, n_h, c, n_l)
        pair_results.append({
            "high_numerator_denominator": [a, n_h], "low_numerator_denominator": [c, n_l],
            "sum_of_candidate_denominators": n_h + n_l,
            "ordinary_unadjusted_two_sided_pearson_chi_square_df1": round(stat, 10),
            "ordinary_unadjusted_two_sided_pearson_p": round(p, 10),
            "p_matches_printed_to_three_decimals": float(center - gap) <= p < float(center + gap),
        })

results = {
    "full_group_arithmetic": {
        "total": total,
        "low_group_n_from_print": low,
        "high_group_n_if_two_groups_exhaust_total": high,
        "low_group_baseline_pct": round(100 * low / total, 10),
        "low_group_baseline_pct_matches_printing": in_printed_pct(low, total, d["study"]["printed_low_group_pct_tenths"]),
        "full_group_integer_numerator_candidates_high": [x for x,n in h if n == high],
        "full_group_integer_numerator_candidates_low": [x for x,n in l if n == low],
    },
    "candidate_evaluable_count_pairs_only": pair_results,
}
assert len(pair_results) == 3
assert sum(x["p_matches_printed_to_three_decimals"] for x in pair_results) == 1
assert not any(results["full_group_arithmetic"][key] for key in (
    "full_group_integer_numerator_candidates_high", "full_group_integer_numerator_candidates_low"))
print(json.dumps(results, ensure_ascii=False, indent=2))
