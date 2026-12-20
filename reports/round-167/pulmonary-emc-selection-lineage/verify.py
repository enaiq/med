"""Offline arithmetic for published pulmonary EMC aggregates and issue metadata."""
import json
from datetime import date
from fractions import Fraction as F


def ratio(num, den):
    value = F(num, den)
    return {"fraction": str(value), "percent": round(100 * float(value), 9)}


def denominator_candidates(numerator, published_percent, maximum):
    center = F(published_percent)
    half_unit = F(1, 20)
    return [d for d in range(max(1, numerator), maximum + 1)
            if center - half_unit <= F(100 * numerator, d) < center + half_unit]


def paired_sets(n, a, b):
    """Sharp cardinality bounds from two set sizes and a public total only."""
    common_lo, common_hi = max(0, a + b - n), min(a, b)
    return {"intersection": [common_lo, common_hi],
            "first_only": [a - common_hi, a - common_lo],
            "second_only": [b - common_hi, b - common_lo],
            "union": [a + b - common_hi, a + b - common_lo]}


def main():
    # Cheng et al., Literature review / Discussion / numbered reference list.
    refs = {4, 6, 7, 9, 20} | set(range(11, 19)) | set(range(26, 44))
    late = date(2025, 3, 7)
    cutoff = date(2025, 1, 1)
    normal_results, pet_count = 4, 10
    # Citation labels are counts of references, not measurements of individual patients.
    elevated_ref_numbers = [26, 32, 33, 43]
    normal_ref_numbers = [12, 17, 28, 29, 31, 34]
    treatment = [20, 7, 6, 1, 1, 2]
    quoted_proc_percent = ["54.1", "18.9", "16.2", "2.7"]
    dset = [denominator_candidates(n, q, 44)
            for n, q in zip(treatment, quoted_proc_percent)]
    outcome = [30, 2, 1, 1, 10]
    dated = 32
    known_outcome = sum(outcome[:3])
    hyp_majority_normal = [n for n in range(pet_count + 1) if n > pet_count / 2]
    visits = paired_sets(sum(outcome), known_outcome, dated)

    # Chen et al., domestic journal, published review summary only.
    n_chen, event, event_free = 29, 3, 23
    located = event + event_free
    other = n_chen - located

    # Nakashima et al., historical review; recurrence and metastasis can overlap.
    hist = paired_sets(50, 6, 4)
    out = {
        "cheng_search_scope": {
            "grouped_reference_count": len(refs),
            "cutoff_before": cutoff.isoformat(),
            "ref_43_publication": late.isoformat(),
            "ref_43_elapsed_days_after_boundary": (late - cutoff).days,
            "ref_43_cited_in_selection": 43 in refs,
            "ref_43_cited_in_pet_elevated_list": 43 in elevated_ref_numbers,
            "japanese_language_ref_numbers_in_selection_list": [x for x in [37, 38] if x in refs],
            "candidate_cases_arithmetic": 50 - (3 + 2 + 1),
        },
        "cheng_pet_labels": {
            "result_patients": pet_count,
            "result_normal": normal_results,
            "discussion_reference_counts_normal_elevated": [len(normal_ref_numbers), len(elevated_ref_numbers)],
            "separate_reference_numbers": len(set(normal_ref_numbers + elevated_ref_numbers)),
            "common_count_if_result_and_majority_use_same_people": [
                n for n in hyp_majority_normal if n == normal_results
            ],
        },
        "cheng_surgery": {
            "enumerated_surgery_total": sum(treatment),
            "discussion_percentages_implied_surgery_n": dset,
            "joint_surgery_denominators_to_44": sorted(set(dset[0]).intersection(*dset[1:])),
            "result_pneumonectomy": treatment[1],
            "discussion_size_availability_total": 4 + 2,
            "difference_in_pneumonectomy_counts": treatment[1] - (4 + 2),
            "bronchoscopy_whole_cohort": ratio(4, 44),
        },
        "cheng_follow_up_sets": {
            "n": sum(outcome), "with_time": dated, "determinate": known_outcome,
            "outcome_partition": outcome, "bounds": visits,
        },
        "chen_domestic_literature_coverage": {
            "n": n_chen, "with_explicit_class": located, "other": other,
            "published_composite_fraction_if_evaluable": ratio(event, located),
            "whole_cohort_fraction_conditional_lower": ratio(event, n_chen),
            "whole_cohort_fraction_conditional_upper": ratio(event + other, n_chen),
            "treatment_group_total": 28 + 1,
        },
        "nakashima_2018_positive_control": {
            "literature_total": 32 + 24, "follow_up_total": 50,
            "possible_union_of_two_published_event_sets_if_same_50": hist["union"],
            "pulmonary_postoperative_recommendation_as_cited_years": 3,
        },
    }
    assert out["cheng_search_scope"]["ref_43_elapsed_days_after_boundary"] == 65
    assert out["cheng_search_scope"]["candidate_cases_arithmetic"] == 44
    assert out["cheng_surgery"]["joint_surgery_denominators_to_44"] == [37]
    assert out["cheng_follow_up_sets"]["bounds"]["first_only"] == [1, 12]
    assert sum(outcome) == 44 and other == 3
    assert not out["cheng_pet_labels"]["common_count_if_result_and_majority_use_same_people"]
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
