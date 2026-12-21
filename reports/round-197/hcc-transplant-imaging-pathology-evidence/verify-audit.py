#!/usr/bin/env python3
"""Recompute only the published aggregates for the HCC explant evidence audit.

Python standard library, local JSON input, no network.
"""
from fractions import Fraction
import json
from pathlib import Path


def fraction_string(a, b):
    return f"{a}/{b}"


def percent(a, b):
    return 100 * Fraction(a, b)


def decimals(s):
    return len(s.partition(".")[2])


def matches_pub(actual, printed):
    """Nearest displayed percent, including both half-ties conservatively."""
    step = Fraction(1, 10 ** decimals(printed))
    return abs(actual - Fraction(printed)) <= step / 2


def candidate_counts(n, printed):
    return [x for x in range(n + 1) if matches_pub(percent(x, n), printed)]


def align_ranges(ranges, n):
    out = []
    for row in ranges:
        low = candidate_counts(n, row["low"])
        high = candidate_counts(n, row["high"])
        assert len(low) == len(high) == 1 and low[0] <= high[0]
        r = {
            "modality": row["modality"], "printed_pct": [row["low"], row["high"]],
            "compatible_correct_counts_at_range_endpoints": [low[0], high[0]],
            "assumed_common_person_count": n,
        }
        if "reader" in row:
            r["reader"] = row["reader"]
        out.append(r)
    return out


def sensitivity_pairs(o):
    n = o["results_categories"]["hcc"]
    out = []
    for row in o["sensitivity_by_reader"]:
        upper = row["all_visible_lesion_types_in_results"]
        tuples = [
            (x, m) for x in candidate_counts(n, row["all_pathology_pct"])
            for m in range(max(1, x), min(n, upper) + 1)
            if matches_pub(percent(x, m), row["matched_pct"])
        ]
        assert len(tuples) == 1
        tp, m = tuples[0]
        out.append({
            "modality": row["modality"], "reader": row["reader"],
            "printed_pct": [row["all_pathology_pct"], row["matched_pct"]],
            "total_visible_all_histology_classes_printed": upper,
            "conditional_hcc_nesting_unique_pair": [fraction_string(tp, n), fraction_string(tp, m)],
            "missing_hcc_from_imaging_visible_denominator_conditional": n - m,
            "recomputed_pct": [round(float(percent(tp, n)), 8), round(float(percent(tp, m)), 8)],
            "change_pp": round(float(percent(tp, m) - percent(tp, n)), 8),
        })
    return out


def main():
    inputs = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    old, new = inputs["published_2022"], inputs["published_2023"]
    n = new["transplanted_people"]
    eligible = new["eligible_by_pathology_milan"]
    not_eligible = n - eligible
    case_rows = align_ranges(new["case_accuracy_abstract"], n)
    for row in case_rows:
        row["compatible_correct_not_eligible_by_milan_ranges_at_accuracy_endpoints"] = {
            str(c): [max(0, c - eligible), min(not_eligible, c)]
            for c in row["compatible_correct_counts_at_range_endpoints"]
        }

    abstract = old["abstract_categories"]
    results = old["results_categories"]
    body_non_hcc_total = results["other_malignant"] + results["benign"]
    kept_lesions_if_common_partition = old["transplanted_lesions"] - old["excluded_lesions"]
    lesion_total_23 = new["untreated_lesions"] + new["treated_observations"]
    same_subtraction_hypothesis = lesion_total_23 - old["excluded_lesions"]
    res = {
        "cohort_flow": {
            "people_2022_published_subtraction": old["transplanted_people"] - old["excluded_people"],
            "people_2022_published_retained": old["retained_people"],
            "lesions_2022_published_subtraction": kept_lesions_if_common_partition,
            "lesions_2022_published_retained": old["retained_lesions"],
            "retained_lesion_discrepancy_2022": old["retained_lesions"] - kept_lesions_if_common_partition,
            "lesions_2023_reported_aggregate_sum": lesion_total_23,
            "cross_article_conditional_subtraction_only": same_subtraction_hypothesis,
        },
        "pathology_categories_2022": {
            "abstract_labeled_non_hcc_malignancy": abstract["stated_non_hcc_malignancy"],
            "results_non_hcc_total": body_non_hcc_total,
            "results_non_hcc_malignancy": results["other_malignant"],
            "results_benign": results["benign"],
            "total_from_abstract_labels": sum(abstract.values()),
            "total_from_results_categories": sum(results.values()),
            "results_all_malignant": results["hcc"] + results["other_malignant"],
            "abstract_label_minus_results_malignant_non_hcc": abstract["stated_non_hcc_malignancy"] - results["other_malignant"],
        },
        "lr_4_5_sensitivity_2022": sensitivity_pairs(old),
        "simulated_milan_eligibility_2022": align_ranges(old["simulated_milan_accuracy_ranges_pct"], old["retained_people"]),
        "simulated_milan_eligibility_2023": {
            "case_reference_eligible": eligible,
            "case_reference_not_eligible": not_eligible,
            "baseline_all_eligible_correct_pct": round(float(percent(eligible, n)), 8),
            "roles_observed_in_results": new["case_accuracy_results_p_roles"],
            "bounds_at_abstract_range_endpoints": case_rows,
        },
        "lr_4_5_pooled_gee_sensitivity_pct_verbatim_values_2023": new["gee_pooled_lr_4_5_sensitivity_pct"],
    }
    assert res["cohort_flow"]["retained_lesion_discrepancy_2022"] == 10
    assert res["cohort_flow"]["people_2022_published_subtraction"] == old["retained_people"]
    assert same_subtraction_hypothesis == old["retained_lesions"]
    assert sum(abstract.values()) == sum(results.values()) == old["retained_lesions"]
    assert abstract["stated_non_hcc_malignancy"] == body_non_hcc_total
    assert res["pathology_categories_2022"]["abstract_label_minus_results_malignant_non_hcc"] == results["benign"]
    assert [r["conditional_hcc_nesting_unique_pair"] for r in res["lr_4_5_sensitivity_2022"]] == [
        ["70/103", "70/73"], ["54/103", "54/72"], ["32/103", "32/42"], ["24/103", "24/38"]]
    p_roles = [(r["modality"], r["p"]) for r in new["case_accuracy_results_p_roles"]]
    assert p_roles == [(r["modality"], r["p"]) for r in new["case_accuracy_abstract"]]
    print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
