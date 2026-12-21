#!/usr/bin/env python3
"""Replay the audit from printed group-level counts only."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
H = D["historical_zhang"]
bca, bcac = H["cohort_sizes"]
cats = H["bcac_aggregate_symptom_counts"]
j = H["bcac_symptom_bundled_index_zero_based"]
shown = int(H["bcac_published_bundled_pct"])
kept = sum(cats) - cats[j]

def rate(n, d):
    return {"n": n, "denominator": d, "percent": round(100.0 * n / d, 9)}


def fisher_probability_order(k1, n1, k2, n2):
    total_pos = k1 + k2
    lo, hi = max(0, total_pos - n2), min(n1, total_pos)
    observed = comb(n1, k1) * comb(n2, k2)
    weights = [comb(n1, x) * comb(n2, total_pos - x) for x in range(lo, hi + 1)]
    exact = Fraction(sum(w for w in weights if w <= observed), sum(weights))
    return {"p": float(exact), "exact_fraction": str(exact),
            "p_definition": "two-sided probability ordering at fixed margins"}


exact_hits = [i for i in range(bcac + 1) if Fraction(100 * i, bcac) == shown]
assert exact_hits == [9]
assert [sum(r) for r in H["preoperative_counts"]] == [bca, bcac]
assert sum(H["bca_aggregate_symptom_counts"]) == bca
assert cats[j] == 7 and sum(cats) == 23 and kept == 16
assert bcac - kept == exact_hits[0]
calcs = {
    "context_original_reference": D["consensus"],
    "published_groups_and_age": {"sizes": [bca, bcac], "age_ranges_years": H["published_age_ranges_years"]},
    "clinical_symptoms": {
        "printed_bundled_count_as_rate": rate(cats[j], bcac),
        "printed_bundled_percentage": shown,
        "counts_exactly_at_printed_percentage": exact_hits,
        "all_five_published_counts_sum": sum(cats),
        "union_cardinality_upper_bound_at_printed_counts": min(bcac, sum(cats)),
        "minimum_unrepresented_from_any_overlap_pattern": bcac - min(bcac, sum(cats)),
        "candidate_if_disjoint_exhaustive_and_other_counts_fixed": bcac - kept,
        "neighboring_positive_controls": [rate(cats[k], bcac) for k in (0, 1, 4)],
    },
    "radiology_distinct_endpoint": {
        "counts_by_published_order": H["preoperative_counts"],
        "closed_row_totals": [sum(r) for r in H["preoperative_counts"]],
        "exact_match_count_each_pathologic_group": [H["preoperative_counts"][0][0], H["preoperative_counts"][1][1]],
    },
    "laboratory_different_statistical_questions": {
        "reported_comparison_of_levels_p": H["published_continuous_ca199_comparison_p"],
        "printed_elevated_counts_as_rates": [rate(k, n) for k, n in zip(H["elevated_ca199_counts"], [bca, bcac])],
        "recomputed_binary_rate_p": fisher_probability_order(H["elevated_ca199_counts"][0], bca,
                                                             H["elevated_ca199_counts"][1], bcac),
    },
    "liu_independent_diagnostic_label_comparator": D["liu_modern"],
}
L = D["liu_modern"]
assert L["multilocular_cyst"] + L["hepatic_MCN"] == L["n"]
print(json.dumps(calcs, ensure_ascii=False, indent=2, sort_keys=True))
