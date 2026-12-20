"""R149: offline verification of public SMZL aggregates."""
from fractions import Fraction as Q
from math import exp, log, sqrt, erfc
from statistics import NormalDist
import json


def pct(k, n):
    return round(float(Q(k * 100, n)), 9)


def odds(a, b, c, d):
    return Q(a * d, b * c)


def logit2(a, b, c, d):
    estimate = float(odds(a, b, c, d))
    se = sqrt(sum(1 / x for x in (a, b, c, d)))
    z = NormalDist().inv_cdf(.975)
    lo, hi = [exp(log(estimate) + e * z * se) for e in (-1, 1)]
    return {"cells": [a, b, c, d], "OR": estimate, "CI95": [lo, hi],
            "P": erfc(abs(log(estimate)) / se / sqrt(2))}


def rounds_fraction(value, digits, reference):
    h = Q(1, 2 * 10**digits)
    target = Q(reference)
    return target - h <= value < target + h


printed_OR = "9.136"
compatible_subsets = sum(rounds_fraction(odds(a, b, c, d), 3, printed_OR)
                         for a in range(1, 7) for b in range(1, 5)
                         for c in range(1, 16) for d in range(1, 64))
fingerprint_later_group = [(c, d) for c in range(1, 78) for d in range(1, 79 - c)
                           if rounds_fraction(odds(6, 4, c, d), 3, printed_OR)]

groups = {"IIL": ([29, 70, 61], [18, 44, 38]),
          "HPLL": ([28, 94, 38], [18, 44, 38]),
          "HHC": ([57, 64, 34], [37, 41, 22])}
risk_block = {}
for name, (ns, printed) in groups.items():
    total = sum(ns)
    risk_block[name] = {"n": ns, "total": total, "printed_pct": printed,
                        "recomputed_pct": [pct(x, total) for x in ns],
                        "printed_percent_rounding_matches": [rounds_fraction(Q(100 * k, total), 0, label)
                                                              for k, label in zip(ns, printed)]}

out = {
    "wang_2025_Ruijin_88": {
        "group_totals_early_progression_then_other": [10, 78],
        "baseline_B_symptom_and_ECOG_totals": [5 + 25, 8 + 27],
        "baseline_B_symptom_and_ECOG_pct_out_of_88": [pct(30, 88), pct(35, 88)],
        "baseline_pct_out_of_78_matches_printed": [
            rounds_fraction(Q(3000, 78), 1, "38.5"), rounds_fraction(Q(3500, 78), 1, "44.9")],
        "unadjusted_binary_logit": {
            "cell_definition": ["POD24 positive exposure", "POD24 comparison",
                                "other group positive exposure", "other group comparison"],
            "ECOG_OR_control": logit2(8, 2, 27, 51),
            "aaIPI_OR_control": logit2(5, 5, 12, 66),
            "transformation_OR_control": logit2(4, 6, 6, 72),
            "response_numbers_printed": {"entire": 67, "POD24": 4, "other_by_subtraction": 63},
            "response_cohort_complement_OR_under_binary_assumptions": logit2(6, 4, 15, 63),
            "positive_integer_subsets_within_published_cell_caps_rounding_to_9_136": compatible_subsets,
            "response_fingerprint_allow_other_group_to_be_78_and_ignore_63_cap": fingerprint_later_group,
            "fingerprint_OR_CI_and_P_for_descriptive_comparison": logit2(6, 4, 11, 67),
            "same_paper_adjusted_result_printed": {"OR_label": "HR", "value": 8.253,
                                                  "CI95": [1.681, 40.518], "P": .009},
        },
        "POD24_from_diagnosis_pct": pct(10, 88),
        "maximum_calendar_month_difference_latest_inclusion_month_to_cutoff_month": (2024 - 2022) * 12 + 2 - 10,
    },
    "yan_2017_table4": risk_block,
    "fil_nf10_2019": {
        "registry_total": 1325, "analyzed_immediate_therapy_MZL": 321, "POD24": 59,
        "source_final_abstract_OS_3_year": [53, 95],
        "source_public_indexed_first_edition_results_OS_3_year": [53, 88],
        "source_indexed_results_control_CI_printed": [89, 98],
        "source_printed_control_point_minus_CI_lower_percentage_points": 88 - 89,
        "china_2025_discussion_cited_3yr_OS_values": [53, 88],
        "china_cited_OS_gap_change_pp_using_abstract_instead": (95 - 53) - (88 - 53),
    },
    "lyu_2020_HPLL_citation": {
        "Tianjin_group": 106, "POD24": 17,
        "HPLL_source_n": 593, "HPLL_source_development_and_validation": [366, 227],
        "HPLL_source_5y_LSS": [94, 78, 69], "Lyu_discussion_labels_triplet": "OS",
    },
}
assert compatible_subsets == 0
assert fingerprint_later_group == [(11, 67)]
u = out["wang_2025_Ruijin_88"]["unadjusted_binary_logit"]
assert format(u["ECOG_OR_control"]["OR"], ".3f") == "7.556"
assert [format(z, ".3f") for z in u["fingerprint_OR_CI_and_P_for_descriptive_comparison"]["CI95"]] == ["2.216", "37.675"]
assert risk_block["IIL"]["printed_percent_rounding_matches"] == [True] * 3
assert risk_block["HPLL"]["printed_percent_rounding_matches"] == [True, False, False]
assert risk_block["HHC"]["printed_percent_rounding_matches"] == [True] * 3
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
