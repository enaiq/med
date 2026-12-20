#!/usr/bin/env python3
"""Offline aggregate checks for pulmonary IMA grading and STAS–OS lineage."""
import json
from fractions import Fraction
from math import erfc, exp, log, sqrt

LI = {
    "Shanghai_training": {
        "n": 692, "mucinous_pure_mixed": (62, 38),
        "pattern_lepidic_papillary_acinar_mucinous_micropapillary_complex_solid":
            (259, 139, 107, 100, 21, 5, 61),
        "table1_revised": (245, 316, 131), "table1_IASLC": (290, 236, 166),
        "text_original": (245, 316, 131), "text_expanded": (290, 236, 166),
        "female_male_table1": (404, 288), "death_alive_table1": (123, 569),
        "pTNM_table1": (157, 155, 80, 77, 51, 92, 67, 13),
        "C_expanded_original": (.713, .701), "AUC_expanded_original": (.739, .729),
    },
    "SEER_validation": {
        "n": 7862, "mucinous_pure_mixed": (877, 498),
        "pattern_lepidic_papillary_acinar_mucinous_micropapillary_complex_solid":
            (1595, 624, 2009, 1375, 705, 559, 995),
        "table1_revised": (1476, 3813, 2573), "table1_IASLC": (2209, 3002, 2651),
        "text_first_pat_grad_list": (1476, 3813, 2573),
        "text_expanded": (2209, 3002, 2651),
        "female_male_table1": (4715, 3147), "death_alive_table1": (2190, 5672),
        "pTNM_table1": (462, 2330, 1645, 767, 286, 893, 1266, 213),
        "C_expanded_original": (.707, .692), "AUC_expanded_original": (.742, .675),
    },
}

# The field order follows the public model tables: HR, lower CI, upper CI, printed p.
OS_SOURCES = {
    "Lee_2020": {
        "n_meta": 119, "first_mother_screen": 138,
        "complete_CT": 132, "complete_pathology": 119,
        "survival_excluded_other_malignancies": 10,
        "STAS_adjusted": (5.040, 1.194, 21.28, .028),
        "STAS_unadjusted": (2.501, .864, 7.320, .091),
        "margin_unadjusted": (3.147, 1.185, 8.357, .021),
    },
    "Yoon_2022": {
        "n_meta": 121, "first_mother_screen": 138, "final_prognostic_set": 121,
        "STAS_adjusted": (7.463, 1.702, 32.729, .008),
        "STAS_unadjusted": (2.501, .864, 7.239, .091),
        "margin_unadjusted": (3.147, 1.185, 8.358, .021),
    },
}


def r8(x):
    return round(x, 8)


def summary(beta, se):
    return {
        "HR": r8(exp(beta)), "CI95": [r8(exp(beta - 1.96 * se)), r8(exp(beta + 1.96 * se))],
        "log_SE": r8(se), "two_sided_P": r8(erfc(abs(beta / se) / sqrt(2))),
    }


def fixed_pair(source_rows, assumed_corr=0.0):
    vals = [(log(h), (log(hi) - log(lo)) / 3.92) for h, lo, hi, _ in source_rows]
    w = [1 / s ** 2 for _, s in vals]
    share = [x / sum(w) for x in w]
    beta = sum(a * b for a, (b, s) in zip(share, vals))
    v0 = sum((a * s) ** 2 for a, (b, s) in zip(share, vals))
    cov = 2 * share[0] * share[1] * vals[0][1] * vals[1][1] * assumed_corr
    q = sum(a * (b - beta) ** 2 for a, (b, s) in zip(w, vals))
    return {
        **summary(beta, sqrt(v0 + cov)), "weights": [r8(x) for x in share],
        "Q_under_independent_model": r8(q),
        "I2_under_independent_model": r8(max(0., (q - 1.) / q)) if q else 0.,
    }


def grade_results():
    out = {}
    for name, d in LI.items():
        pattern = d["pattern_lepidic_papillary_acinar_mucinous_micropapillary_complex_solid"]
        core = d["n"]
        lepidic, papillary, acinar, mucin = pattern[:4]
        pure, mixed = d["mucinous_pure_mixed"]
        a, b = d["table1_IASLC"], d["table1_revised"]
        assert sum(pattern) == sum(a) == sum(b) == core
        assert mucin == pure + mixed
        assert sum(d["pTNM_table1"]) == sum(d["female_male_table1"]) == sum(d["death_alive_table1"]) == core
        assert tuple(d["text_expanded"]) == a
        assert d.get("text_original", d.get("text_first_pat_grad_list")) == b
        out[name] = {
            "Table1_all_N": core,
            "Table1_IASLC_G1_G2_G3": a, "Table1_revised_G1_G2_G3": b,
            "Prose_expanded_G1_G2_G3": d["text_expanded"],
            "Table1_pure_mixed_counts": [pure, mixed],
            "Table1_pure_mixed_percent_recomputed": [r8(100 * n / mucin) for n in (pure, mixed)],
            "Figure3_4_legend_old_scheme_expected_full_eligible_n": core - mucin,
            "Table1_reported_old_population_minus_old_legend_upper": mucin,
            "Table1_lepidic_predominant": lepidic,
            "Table1_IASLC_G1_above_lepidic_upper": a[0] - lepidic,
            "Table1_nonmucinous_acinar_papillary_G2_upper": papillary + acinar,
            "Table1_IASLC_G2_minus_nonmucinous_upper": a[1] - (papillary + acinar),
            "Expanded_G1_upper_allowing_all_mixed_but_no_pure_to_be_lepidic": lepidic + mixed,
            "Prose_expanded_G1_minus_upper_allowing_all_mixed": a[0] - (lepidic + mixed),
            "expanded_G2_component_upper": papillary + acinar + mucin,
            "C_difference_reported": r8(d["C_expanded_original"][0] - d["C_expanded_original"][1]),
            "AUC_difference_reported": r8(d["AUC_expanded_original"][0] - d["AUC_expanded_original"][1]),
            "female_male_percent": [r8(100 * n / core) for n in d["female_male_table1"]],
            "controls": {"pattern": sum(pattern), "pTNM": sum(d["pTNM_table1"]), "alive_plus_dead": sum(d["death_alive_table1"])},
        }
    return out


def lineage_results():
    n, m = [v["n_meta"] for v in OS_SOURCES.values()]
    mother = OS_SOURCES["Lee_2020"]["first_mother_screen"]
    assert mother == OS_SOURCES["Yoon_2022"]["first_mother_screen"]
    studies = list(OS_SOURCES.values())
    adjusted = [d["STAS_adjusted"] for d in studies]
    pair = fixed_pair(adjusted)
    assert [round(pair["HR"], 2), *(round(x, 2) for x in pair["CI95"]), round(pair["two_sided_P"], 3)] == [6.10, 2.17, 17.12, .001]
    uh = [d["STAS_unadjusted"] for d in studies]
    mh = [d["margin_unadjusted"] for d in studies]
    assert [uh[0][i] for i in (0, 1, 3)] == [uh[1][i] for i in (0, 1, 3)]
    assert [mh[0][i] for i in (0, 1, 3)] == [mh[1][i] for i in (0, 1, 3)]
    nominal_all = sum([26, 98, 31, 72, 47, 51, 317, 81, 99, 121, 119])
    lee_possible_STAS_OS_after_documented_10_exclusions = n - studies[0]["survival_excluded_other_malignancies"]
    assert nominal_all == 1062 and n + m == 240 and n + m + 99 == 339
    return {
        "Zhao_Tables1_2_3_nominal_n": {"all": nominal_all, "adjusted_STAS_OS": n+m, "unadjusted_STAS_OS": n+m+99},
        "mother_source_n": mother,
        "Lee_table1_n": n, "Yoon_table1_n": m, "Oki_table1_n": 99,
        "printed_source_membership_overlap_lower": n + m - mother,
        "printed_source_membership_overlap_upper": min(n, m),
        "printed_adjusted_STAS_OS_unique_source_membership_interval": [max(n, m), mother],
        "printed_unadjusted_STAS_OS_max_unique_with_99_Oki_under_disjointness": mother+99,
        "sensitivity_minimum_design_overlap_if_Lee_109_and_Yoon_121": lee_possible_STAS_OS_after_documented_10_exclusions + m - mother,
        "source_aggregates": OS_SOURCES,
        "fixed_ordinary_independence_adjusted": pair,
        "keep_one_adjusted": {
            name: summary(log(v["STAS_adjusted"][0]), (log(v["STAS_adjusted"][2]) - log(v["STAS_adjusted"][1])) / 3.92)
            for name, v in OS_SOURCES.items()
        },
        "fixed_weights_sensitivity_unknown_corr": {
            str(rho): fixed_pair(adjusted, rho) for rho in (.25, .50, .75, 1.0)
        },
        "joint_report_exact_triplet_controls": ["same_unadjusted_STAS_HR_lower_P", "same_unadjusted_margin_HR_lower_P"],
    }


def rounded_candidates(printed_percent, places, max_denominator):
    target = Fraction(printed_percent)
    half_ulp = Fraction(1, 2 * 10 ** places)
    matches = []
    for d in range(1, max_denominator + 1):
        for k in range(d + 1):
            x = Fraction(100 * k, d)
            if target - half_ulp <= x < target + half_ulp:
                matches.append([k, d])
    return matches


def independent_controls():
    # Hao: 14 GMA and n=30 simple subtype aggregate; CMA subset at most the remaining 16.
    hao = {"GMA_n": 14, "MUC6_GMA_percent_printed": "92.93",
           "candidate_if_one_tested_case_unit_and_at_most_14": rounded_candidates("92.93", 2, 14),
           "nearest_with_14_denominator": r8(1300/14),
           "CMA_positive_rounding_candidates_with_at_most_16": rounded_candidates("8.33", 2, 16),
           "MNMA_positive_rounding_candidates_with_10": [a for a in rounded_candidates("20.00", 2, 10) if a[1] == 10]}
    assert not hao["candidate_if_one_tested_case_unit_and_at_most_14"]
    assert hao["CMA_positive_rounding_candidates_with_at_most_16"] == [[1,12]]
    # Wang Table 2: the first-listed clinical subtype is the consistent reference when
    # the HRs are paired with the published direction and stage comparator (Table 1).
    wang = {"n_train_external": [78, 66], "pneumonic_solitary": [[12,66],[10,56]],
            "mixed_pure": [[10,68],[17,49]], "Table2_adjusted_log_Wald": {}}
    wt = {"PFS_solitary_vs_pneumonic": (.352, .153, .812, .014),
          "OS_solitary_vs_pneumonic": (.333, .135, .824, .017),
          "PFS_pure_vs_mixed": (.096, .041, .228, "<.001"),
          "OS_pure_vs_mixed": (.182, .065, .507, .001),
          "PFS_size_per_cm": (1.401, 1.134, 1.730, .002),
          "OS_size_per_cm": (1.463, 1.169, 1.831, .001)}
    for label, (h,lo,hi,p) in wt.items():
        s = (log(hi) - log(lo)) / 3.92
        a = summary(log(h), s)
        a.update({"HR_CI_printed":[h,lo,hi],"P_printed":p,
                  "reverse_reference_HR":r8(1/h), "reverse_reference_CI":[r8(1/hi),r8(1/lo)]})
        wang["Table2_adjusted_log_Wald"][label] = a
    return {"Hao_2024":hao, "Wang_2024":wang}


if __name__ == "__main__":
    print(json.dumps({"Li_2026_grading": grade_results(), "Zhao_2024_STAS_OS": lineage_results(),
                      "domestic_independent_controls": independent_controls()}, indent=2, ensure_ascii=False, sort_keys=True))
