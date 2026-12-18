#!/usr/bin/env python3
"""Reconstruct empirical ROC rate denominators from Huang 2018 Tables S2–S3."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

P = Path(__file__).parent
X = json.loads((P / "cells.json").read_text(encoding="utf-8"))
E = Fraction(1, 2000)  # ±0.0005 on a proportion printed to 3 decimals


def matching_counts(denom, rate):
    nearest_below = int(denom * rate)
    return [
        count
        for count in [nearest_below, nearest_below + 1]
        if 0 <= count <= denom and abs(Fraction(count, denom) - rate) <= E
    ]


def rates_for_group(group, field, indexed_mci_case, indexed_mci_control):
    if field == "NC":
        return [
            Fraction(row["specificity"]) for row in group[indexed_mci_case]
        ]
    return [
        *[Fraction(row["sensitivity"]) for row in group[indexed_mci_case]],
        *[Fraction(row["specificity"]) for row in group[indexed_mci_control]],
    ]


def possible_denoms(total_n, rates):
    return [
        n for n in range(1, total_n + 1)
        if all(matching_counts(n, p) for p in rates)
    ]


def audit():
    output = {"ROC_subgroup_denominators": {}, "AD_endpoint": []}
    for field in ("NC", "MCI"):
        n = X["aggregate_n"][field]
        rates = [
            rates_for_group(g["ROC"], field, "NC_vs_MCI", "MCI_vs_AD") for g in X["strata"]
        ]
        sets = [possible_denoms(n, r) for r in rates]
        compatible = [triplet for triplet in product(*sets) if sum(triplet) == n]
        printed_n = [g["S2_n"][field] for g in X["strata"]]
        assert len(compatible) == 1
        assert tuple(printed_n) not in compatible
        estimated_n = compatible[0]
        output["ROC_subgroup_denominators"][field] = {
            "S2_printed_counts": printed_n,
            "per_stratum_feasible_denominator_counts": list(map(len, sets)),
            "per_stratum_minimum_feasible_denominator": [min(s) for s in sets],
            "all_compatible_triplets_at_published_total": compatible,
            "reconstructed_minus_S2": [a - b for a, b in zip(estimated_n, printed_n)],
            "rates": [
                {
                    "education": g["education"],
                    "printed_rates": [float(p) for p in rate_list],
                    "matching_numerators_at_S2_n": [matching_counts(n_s2, p) for p in rate_list],
                    "matching_numerators_at_reconstructed_n": [matching_counts(n_hat, p) for p in rate_list],
                }
                for g, rate_list, n_s2, n_hat in zip(X["strata"], rates, printed_n, estimated_n)
            ],
        }
    matched_mild, matched_pooled = 0, 0
    for g in X["strata"]:
        mild = g["S2_n"]["mild_AD"]
        all_ad = mild + g["S2_n"]["moderate_AD"]
        for entry in g["ROC"]["MCI_vs_AD"]:
            p = Fraction(entry["sensitivity"])
            a, b = matching_counts(mild, p), matching_counts(all_ad, p)
            matched_mild += bool(a)
            matched_pooled += bool(b)
            output["AD_endpoint"].append({
                "education": g["education"], "test": entry["test"],
                "cutoff": entry["cutoff"], "sensitivity": float(p),
                "mild_denominator": mild, "pooled_denominator": all_ad,
                "compatible_mild_numerators": a, "compatible_pooled_numerators": b,
            })
    assert matched_mild == 1 and matched_pooled == 9
    output["AD_endpoint_matches"] = {"mild": matched_mild, "pooled": matched_pooled}
    return output


print(json.dumps(audit(), indent=2, ensure_ascii=False))
