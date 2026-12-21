#!/usr/bin/env python3
"""Recompute R227 from aggregate fields printed in BMC Cancer, DOI 10.1186/s12885-024-12159-z."""
import json
from math import sqrt

def center_check(hr, lower, upper, printed_places=3):
    half_step = 0.5 * 10 ** -printed_places
    point_lo, point_hi = hr-half_step, hr+half_step
    center_lo = sqrt((lower-half_step)*(upper-half_step))
    center_hi = sqrt((lower+half_step)*(upper+half_step))
    return {
        "printed_hr": hr,
        "printed_ci": [lower, upper],
        "geometric_center": round(sqrt(lower*upper), 9),
        "point_outer_rounding_hull": [round(point_lo, 9), round(point_hi, 9)],
        "center_outer_rounding_hull": [round(center_lo, 9), round(center_hi, 9)],
        "hulls_overlap": max(point_lo, center_lo) <= min(point_hi, center_hi),
    }

n = 50
male, female = 28, 22
regions, distant, overlap, total_failure = 9, 10, 2, 19
pfs_neural_sentence = (2.903, 1.037, 8.142, 0.034)
pfs_initial_group_sentence = (2.903, 1.037, 8.142, 0.034)
os_check = center_check(5.497, 1.007, 26.817)
pfs_check = center_check(*pfs_neural_sentence[:3])
union = regions + distant - overlap
gap = total_failure - union

assert male + female == n == 13 + 37
assert pfs_neural_sentence == pfs_initial_group_sentence
assert (union, gap) == (17, 2)
assert not os_check["hulls_overlap"] and not pfs_check["hulls_overlap"]
assert center_check(1.6, 0.8, 3.2, 3)["hulls_overlap"]  # Synthetic positive control.

result = {
    "doi": "10.1186/s12885-024-12159-z",
    "sample": {"size": n, "age_range_years": [28, 68], "median_age_years": 47},
    "sex": {
        "results_male_female": [male, female],
        "results_reordered_female_male": [female, male],
        "discussion_labelled_female_male": [28, 22],
    },
    "pfs_model_reporting": {
        "nerve_invasion_sentence_hr_low_high_p": pfs_neural_sentence,
        "initial_group_sentence_hr_low_high_p": pfs_initial_group_sentence,
        "equal_at_printed_precision": pfs_neural_sentence == pfs_initial_group_sentence,
    },
    "conditional_log_symmetric_intervals": {
        "os": os_check,
        "pfs_shared_triple": pfs_check,
        "synthetic_control_center_matches": center_check(1.6, 0.8, 3.2, 3)["hulls_overlap"],
    },
    "failure_reporting": {
        "any_failure_printed": total_failure,
        "locoregional": regions,
        "distant": distant,
        "locoregional_and_distant": overlap,
        "union": union,
        "total_minus_union": gap,
    },
    "positive_controls": {
        "sex_sum": male+female,
        "stage_sum": 13+37,
        "nerve_invasion_percent_from_counts": 100*21/n,
        "overall_survival_at_5_years_as_printed_percent": 83.9,
        "progression_free_survival_at_5_years_as_printed_percent": 67.5,
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
