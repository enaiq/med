import json

reported_group_n = 10
clinical = {
    "T2N0M0": 3,
    "T3N0M0": 4,
    "T4N0M0": 3,
    "T2N1M0": 1,
}
pathological = {
    "pT2N0M0": 4,
    "pT3N0M0": 3,
    "pT4N0M0": 2,
    "pathological_stage_missing": 1,
}
renji_sites = {"renal_origin": 6, "perirenal_origin": 3}

assert sum(clinical.values()) == 11
assert sum(clinical.values()) - reported_group_n == 1
assert sum(pathological.values()) == reported_group_n
assert sum(renji_sites.values()) == 9
print(json.dumps({
    "zhengzhou_abstract": {
        "reported_group_n": reported_group_n,
        "clinical_stage_counts": clinical,
        "counts_sum": sum(clinical.values()),
        "excess_if_single_stage_per_person_in_one_set": sum(clinical.values()) - reported_group_n,
        "pathological_stage_counts_with_missing": pathological,
        "pathological_sum_including_missing": sum(pathological.values())
    },
    "shanghai_adult_abstract_control": {
        "combined_adults_n": 9,
        "combined_age_range_years": [50, 74],
        "reported_origin_counts": renji_sites
    }
}, indent=2))
