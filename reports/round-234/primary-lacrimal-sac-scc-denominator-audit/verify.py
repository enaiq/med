#!/usr/bin/env python3
"""Recompute the published denominator checks; standard library, no inputs or network."""
from fractions import Fraction as F
from json import dumps


def pct(k, n):
    return F(100*k, n)


def interval_1dp(label):
    centre = F(label)
    return centre - F(1, 20), centre + F(1, 20)


def integer_denominators(k, label):
    lo, hi = interval_1dp(label)
    # An admissible fraction decreases with n, and n>=k and n<=100*k/lo.
    cap = F(100*k, lo)
    return [n for n in range(k, int(cap)+1) if lo <= pct(k, n) < hi]


fudan = {
    "methods_primary_lacrimal_sac_count": 96,
    "results_printed_malignant_fraction": [91, 95],
    "results_printed_malignant_percent": "94.8",
    "malignant_percent_if_95": float(pct(91, 95)),
    "malignant_percent_if_96": float(pct(91, 96)),
    "age_range_years_all_cases": [11, 80],
    "printed_epithelial_n": 83,
    "printed_non_epithelial_n_from_listed_categories": sum([5, 3, 2, 2, 1]),
    "published_epithelial_subclasses": [64, 10, 4, 4, 1],
    "printed_scc_n": 64,
    "candidate_denominators_by_row": {
        "malignant_91_at_94_8": integer_denominators(91, "94.8"),
        "epithelial_83_at_86_5": integer_denominators(83, "86.5"),
        "scc_64_at_66_7": integer_denominators(64, "66.7"),
    },
    "epithelial_percent_if_96": float(pct(83, 96)),
    "scc_percent_if_96": float(pct(64, 96)),
}
assert all(x == [96] for x in fudan["candidate_denominators_by_row"].values())
assert sum(fudan["published_epithelial_subclasses"]) == 83
assert fudan["printed_epithelial_n"] + fudan["printed_non_epithelial_n_from_listed_categories"] == 96

tj = {"all_lacrimal_drainage_patients": 64, "all_lacrimal_drainage_eyes": 65,
      "anatomic_patient_counts_punctum_canaliculus_sac": [17, 2, 45],
      "group_counts_benign_borderline_malignant": [51, 4, 9],
      "sac_patient_counts_benign_borderline_malignant": [32, 4, 9],
      "adult_primary_malignant_lacrimal_sac_n": 9, "adult_primary_sac_scc_n": 3}
assert sum(tj["anatomic_patient_counts_punctum_canaliculus_sac"]) == tj["all_lacrimal_drainage_patients"]
assert sum(tj["group_counts_benign_borderline_malignant"]) == tj["all_lacrimal_drainage_patients"]
assert sum(tj["sac_patient_counts_benign_borderline_malignant"]) == tj["anatomic_patient_counts_punctum_canaliculus_sac"][2]
tj["scc_percent_within_9_malignant_primary_sac_patients"] = float(pct(3, 9))
print(dumps({"fudan_publication_accounting_2007": fudan, "tianjin_age_stratum_accounting_2020": tj}, indent=2))
