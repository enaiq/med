#!/usr/bin/env python3
"""Audit formal GIST aggregate fields; standard library, no data acquisition."""
from fractions import Fraction as F
from math import exp, floor, sqrt
import json

D = {
    "training": {
        "n": 318, "k1": 79, "k3": 237,
        "PLR": ("255.88", "56.93", "121.10", "259.62"),
        "NLR": ("5.71", "1.99", "1.82", "4.61"),
    },
    "external": {
        "n": 106, "k1": 26,
        "PLR": ("199.88", "109.25", "119.31", "250.16"),
        "NLR": ("3.40", "2.85", "1.95", "3.72"),
    },
}
E = F("0.005")
LE275, GT275 = 247, 71

def fp(x):
    return round(float(x), 10)

def caps_variance(n, mean_lo, blocks):
    # Disjoint ordered blocks of (count, relaxed upper cap).
    r = n - sum(k for k, a in blocks)
    assert 0 < r and all(k > 0 for k, a in blocks)
    h = (n * mean_lo - sum(k*a for k,a in blocks))/r
    assert h >= mean_lo and h >= max(cap for k, cap in blocks)
    return (sum(k * (cap - mean_lo)**2 for k,cap in blocks)
            + r * (h - mean_lo)**2) / n

def audit(group, name):
    data = D[group]
    n, k1 = data["n"], data["k1"]
    mu, sd, a, b = map(F, data[name])
    m, s, a_hi, b_hi = mu-E, sd+E, a+E, b+E
    var1 = caps_variance(n, m, [(k1,a_hi)])
    out = {
        "published": {"mean": fp(mu), "sd": fp(sd), "q1": fp(a), "q3": fp(b)},
        "assumed_observation_count": n,
        "q1_guaranteed_count_under_convention": k1,
        "printed_sd_rounding_upper": fp(s),
        "q1_min_population_sd": fp(sqrt(var1)),
        "q1_lower_bound_exceeds_print_ceiling": var1 > s*s,
    }
    if group == "training":
        k3 = data["k3"]
        blocks = [(k1,a_hi),(k3-k1,b_hi)]
        var2 = caps_variance(n,m,blocks)
        limit_frac = s*s / (s*s+(m-a_hi)**2)
        out.update({
            "q1_and_q3_order_prefix_counts": [k1,k3],
            "q1_q3_min_population_sd": fp(sqrt(var2)),
            "q1_q3_lower_bound_exceeds_print_ceiling": var2 > s*s,
            "upper_fraction_at_or_below_q1_from_moments": fp(limit_frac),
            "max_count_at_or_below_q1_from_moments": floor(n * limit_frac),
        })
        if name == "PLR":
            assert LE275 + GT275 == n
            var3 = caps_variance(n,m,blocks+[(LE275-k3,F(275))])
            out.update({
                "count_statement_at_or_below_275": LE275,
                "count_statement_above_275": GT275,
                "q1_q3_split_min_population_sd": fp(sqrt(var3)),
                "q1_q3_split_min_sample_sd": fp(sqrt(var3*n/(n-1))),
                "range_read_upper_endpoint": fp(b_hi),
                "range_read_upper_endpoint_below_275": b_hi < 275,
            })
        else:
            out.update({"range_read_mean_lower": fp(m),
                        "range_read_upper_endpoint": fp(b_hi),
                        "range_read_mean_exceeds_upper_endpoint": m > b_hi})
    return out

def pearson(table):
    n = sum(map(sum,table))
    totals = list(map(sum, zip(*table)))
    result = F(0)
    for row in table:
        for col,v in enumerate(row):
            expect = F(sum(row)*totals[col], n)
            result += (v-expect)**2/expect
    return result

def main():
    rows = {g: {v: audit(g,v) for v in ("PLR","NLR")} for g in D}
    assert all(v["q1_lower_bound_exceeds_print_ceiling"] for v in rows["training"].values())
    assert all(v["q1_q3_lower_bound_exceeds_print_ceiling"] for v in rows["training"].values())
    assert all(not v["q1_lower_bound_exceeds_print_ceiling"] for v in rows["external"].values())
    assert rows["training"]["PLR"]["max_count_at_or_below_q1_from_moments"] == 48
    assert rows["training"]["NLR"]["max_count_at_or_below_q1_from_moments"] == 66
    assert rows["training"]["PLR"]["range_read_upper_endpoint_below_275"]
    assert rows["training"]["NLR"]["range_read_mean_exceeds_upper_endpoint"]
    assert 245+73 == 318 and 59+47 == 106
    china = [[753, 788-753], [163, 265-163]]
    chi2 = pearson(china)
    assert round(float(chi2),3) == 203.138
    result = {
        "four_printed_rows": rows,
        "same_paper_anchors": {
            "analysis_arms": [318,106],
            "publication_total": 424,
            "mitotic_count_le10_gt10": {"training":[245,73], "external":[59,47]},
            "mitotic_count_hpf_in_caption_and_tables": [1,50],
            "exp_table2_plr_coefficient": fp(exp(.969)),
            "exp_table2_mitotic_count_coefficient": fp(exp(1.101)),
        },
        "domestic_primary_control": {
            "primary_stomach_intestine": [794,267],
            "overall": 1061,
            "cd34_positive_tested": [[753,788],[163,265]],
            "cd34_pearson_1df_reported": 203.138,
            "cd34_pearson_1df_reproduced": fp(chi2),
        },
        "same_model_distinct_evaluation_arms": {
            "Lin_2020_cohort_sizes": [318,106],
            "Lin_2020_own_5y_RFS_AUC": [.749,.778],
            "Jiang_2025_cohort_sizes": [696,275],
            "Jiang_2025_reassessed_Lin_5y_RFS_AUC": [.594,.568],
            "Jiang_2025_new_5y_RFS_AUC": [.781,.755],
        },
    }
    assert 794+267 == 1061 and 696+275 == 971 and 318+106 == 424
    print(json.dumps(result, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
