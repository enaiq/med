"""R148 thyroid HTT. Only published counts and fixed text-scope inputs."""
from fractions import Fraction as F
from decimal import Decimal, ROUND_HALF_UP
import json


def pct(k, n):
    return round(float(F(100 * k, n)), 9)


def half_up(k, n, places):
    q = Decimal(1).scaleb(-places)
    return str((Decimal(100) * k / n).quantize(q, rounding=ROUND_HALF_UP))


def complete_prob_bounds(k, tested, all_n):
    # Existing measured classifications held fixed. Other samples left unknown.
    return pct(k, all_n), pct(k + all_n - tested, all_n)


def demographic_diagnostic_bounds(total, confirmed, alternative, unresolved):
    assert confirmed + alternative + unresolved == total
    return pct(confirmed, total), pct(confirmed + unresolved, total)


out = {
    "huang_2026": {
        "printed_counts": {
            "HTT_enrollment": 21, "PTC_comparator": 10, "resected_HTT_group": 19,
            "followup_and_cytology_only_group": 2, "positive_results_HTT_subgroup": 15,
            "discussion_marker_denominator": 19, "marker_negative_in_study_PTC_controls": 10,
        },
        "observed_marker_rate_pct": pct(15, 19),
        "observed_marker_rate_one_decimal_pct": half_up(15, 19, 1),
        "difference_from_100_pct_points": pct(4, 19),
        "cohort_pct_bounds_if_15_by_19_classifications_stay_fixed": complete_prob_bounds(15, 19, 21),
        "old_source_1987": {"discussion_cited_number": 13, "founding_source_tumors": 11,
                            "difference": 13 - 11, "same_mean_followup_years": 10},
        "old_source_2008": {"source_neoplasms": 119, "source_followup_coverage_pct": 96,
                            "printed_Huang_participant_wording_number": 119},
    },
    "hu_2025": {
        "clinical_total": 10, "tested_results_subset": 8, "positive_marker_in_tested": 7,
        "test_coverage_pct": pct(8, 10), "positivity_pct_in_tested": pct(7, 8),
        "cohort_pct_bounds_if_7_by_8_classifications_stay_fixed": complete_prob_bounds(7, 8, 10),
    },
    "nikiforova_2019": {
        "initial_HTT_labels": 17, "HTT_after_blind_pathology_review": 14,
        "HTT_GLIS3_positive": 13, "HTT_GLIS1_positive": 1,
        "HTT_GLIS3_pct_given_reviewed": pct(13, 14),
        "PTC_tested": 220, "PTC_GLIS3_positive": 0, "PTC_GLIS1_positive": 1,
        "PTC_GLIS1_pct": pct(1, 220),
    },
    "marchio_2019": {
        "HTT_published_validation_series": 26, "GLIS3_positive_in_validation": 26,
        "control_neoplasms": 237, "GLIS3_positive_in_controls": 0,
    },
    "ito_2021": {
        "broad_cytology_signature_series_n": 51, "high_suspicion_group_n": 41,
        "table1_subgroup_n": 38, "table1_tested_cytology_n": 12, "table1_positive_cytology_n": 11,
        "12_as_pct_of_41": pct(12, 41), "12_as_pct_of_38": pct(12, 38),
        "integer_percent_41": half_up(12, 41, 0), "integer_percent_38": half_up(12, 38, 0),
        "definitive_histology_HTT_n": 34, "strict_cytology_and_histology_HTT_n": 22,
        "strict_cytology_positive_fraction_pct_of_resected_HTT": pct(22, 34),
        "histology_HTT_marker_positive_pct": pct(34, 34),
        "cytology_tested_resected_HTT_marker_positive_pct": pct(5, 11),
        "broad_cytology_verified_positive_pct_bounds": demographic_diagnostic_bounds(51, 29, 2, 20),
    },
}
assert out["huang_2026"]["observed_marker_rate_one_decimal_pct"] == "78.9"
assert out["huang_2026"]["cohort_pct_bounds_if_15_by_19_classifications_stay_fixed"][1] < 100
assert out["hu_2025"]["test_coverage_pct"] == 80
assert out["nikiforova_2019"]["PTC_GLIS1_positive"] == 1 and out["nikiforova_2019"]["PTC_GLIS3_positive"] == 0
assert out["ito_2021"]["integer_percent_41"] == "29"
assert out["ito_2021"]["integer_percent_38"] == "32"
print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))
