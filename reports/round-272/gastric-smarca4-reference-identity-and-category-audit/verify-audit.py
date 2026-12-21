"""Verify bibliography identity counts and compatibility of published aggregate labels."""
import itertools
import json
from fractions import Fraction
from pathlib import Path


def pct(n, d):
    return round(100 * n / d, 6)


def main():
    data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
    zhang, zhou = data["zhang"], data["zhou"]
    refs = zhang["reference_numbers"]
    by_doi = {}
    for number, ref in refs.items():
        by_doi.setdefault(ref["doi"], []).append(int(number))
    local = zhang["discussion_cited_reference_numbers"]
    cited_unique = sorted({refs[str(number)]["doi"] for number in local})
    count = zhou["cited_evaluator_Huang"]
    (n0, n1, n2) = [v for _, v in count["categories_in_Huang_and_Zhou"]]
    (x0, x1, x2) = count["event_counts_described_by_Zhou_for_same_three_categories"]
    (bn0, bd0), (bn1, bd1) = [pair[1:] for pair in zhou["printed_pooled_two_labels_in_Zhou"]]
    allocations = []
    for to_left, events_left in itertools.product(range(n2 + 1), range(x2 + 1)):
        right = n2 - to_left
        events_right = x2 - events_left
        if events_left > to_left or events_right > right:
            continue
        if (n0 + to_left, n1 + right, x0 + events_left, x1 + events_right) == (bd0, bd1, bn0, bn1):
            allocations.append({"heterogeneous_count_left_right":[to_left,right],
                                "heterogeneous_event_count_left_right":[events_left,events_right]})
    result = {
        "reference_DOI_groups": by_doi,
        "discussion_number_count": len(local),
        "discussion_unique_DOI_count": len(cited_unique),
        "discussion_unique_DOIs": cited_unique,
        "reference_range_36_to_39_number_count": len(refs),
        "reference_range_36_to_39_unique_DOI_count": len(by_doi),
        "ref37_third_author_printed": refs["37"]["author_3"],
        "Zhu_third_author_NLM": data["zhu_ref"]["third_author_nlm"],
        "Zhang_adult_mixed_group_primary_site_count_sum": sum(zhang["primary_site_counts"].values()),
        "Zhu_adult_gastrointestinal_primary_site_count_sum": sum(data["zhu_ref"]["primary_sites"].values()),
        "Zhao_bilingual_marker_count_pct": pct(data["zhao_ref"]["abstract_same_label_count"], data["zhao_ref"]["n"]),
        "Zhu_Zhao_male_fractions_equal": Fraction(data["zhu_ref"]["males"],data["zhu_ref"]["n"]) == Fraction(data["zhao_ref"]["males"],data["zhao_ref"]["n"]),
        "Huang_screening_percentage_with_any_altered_expression": pct(n0+n1+n2,count["screened_gastric_cancer"]),
        "Huang_three_categories_sum": n0+n1+n2,
        "Zhou_three_category_event_counts_sum": x0+x1+x2,
        "Zhou_reported_two_category_denominators_sum": bd0+bd1,
        "Zhou_reported_two_category_numerators_sum": bn0+bn1,
        "whole_original_classes_partition_matches_two_cut": any(
            sum(t[0] for t in pick) == bd0 and sum(t[1] for t in pick) == bn0
            for size in range(1,4)
            for pick in itertools.combinations(zip([n0,n1,n2],[x0,x1,x2]),size)
        ),
        "compatibility_example_given_whole_complete_and_reduced_go_to_separate_buckets": allocations
    }
    print(json.dumps(result, ensure_ascii=False, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
