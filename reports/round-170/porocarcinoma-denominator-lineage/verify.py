"""Check aggregate denominator and endpoint statements for eccrine porocarcinoma."""
import json
from fractions import Fraction as F


def percent(a, b):
    return round(float(F(100*a, b)), 9)


def count_range(label, n, precision):
    center = F(label)
    half = F(1, 2 * 10**precision)
    return (n * (center - half) / 100, n * (center + half) / 100)


def numerators(label, n, precision):
    low, high = count_range(label, n, precision)
    return [x for x in range(n+1) if low <= x < high]


def denominators(num, label, cap, precision):
    return [n for n in range(max(1, num), cap+1)
            if count_range(label,n,precision)[0] <= num < count_range(label,n,precision)[1]]


def main():
    n_salih, affected_salih = 453, 110
    reported_eligible = denominators(affected_salih, "31", n_salih, 0)
    possible_same_integer_denominator = [
        {"n": n, "lymph_node": numerators("19.8", n, 1), "distant": numerators("14.5", n, 1)}
        for n in reported_eligible if numerators("19.8", n, 1) and numerators("14.5", n, 1)
    ]
    for row in possible_same_integer_denominator:
        row["minimum_overlap_if_both_contained_in_the_same_110"] = max(
            0, min(row["lymph_node"]) + min(row["distant"]) - affected_salih)
    two_labels = {}
    for p in ["19.8", "14.5"]:
        a,b = count_range(p,n_salih,1)
        two_labels[p] = {
            "integer_candidate_numerators_over_453": numerators(p,n_salih,1),
            "allowance_for_numerator_from_nearest_tenth_percent": [float(a),float(b)],
        }

    # Site percentages reproduced in the 2022 review with an explicit denominator.
    site_labels = {
        "head_neck": "39.9", "lower_limbs": "33.9",
        "upper_limbs": "8.8", "back": "5.1", "chest": "4.6",
    }
    site_fields = {}
    for name, label in site_labels.items():
        a,b = count_range(label,n_salih,1)
        site_fields[name] = {
            "printed_percent": float(label),
            "integer_numerators_over_453": numerators(label,n_salih,1),
            "nearest_tenth_numerator_interval": [float(a),float(b)],
            "integer_numerators_over_453_if_uniformly_truncated": [
                i for i in range(n_salih+1)
                if int(F(1000*i,n_salih)) == int(F(label)*10)
            ],
        }
    site_joint_sets = [n for n in range(1,n_salih+1)
                       if all(numerators(p,n,1) for p in site_labels.values())]

    # Robson et al., formal abstract: no individual record or overlap reconstruction.
    robson_n, follow_up, in_situ = 69, 54, 7
    robson_fields = [(15,"24"),(11,"18"),(11,"18"),(9,"15")]
    exact_common_denominator = set(range(1, robson_n + 1))
    for events, label in robson_fields:
        exact_common_denominator &= set(denominators(events,label,robson_n,0))
    dist_death_union = 6
    out = {
        "salih_2017_published_counts": {
            "review_total": n_salih,
            "at_presentation_metastasis_count": affected_salih,
            "percent_printed": 31,
            "documented_numerator_over_whole_453_percent": percent(110,453),
            "compatible_denominators_if_percentage_is_unweighted_and_rounded": reported_eligible,
            "number_outside_hypothesized_effective_subset": [
                n_salih-max(reported_eligible), n_salih-min(reported_eligible)],
            "conditional_full_denominator_rate_bounds_if_missing_statuses_are_binary": [
                percent(affected_salih,n_salih),
                percent(affected_salih+n_salih-min(reported_eligible),n_salih)],
        },
        "review_2022_anatomical_sites_over_stated_n453": site_fields,
        "review_2022_site_joint_possible_denominators_up_to_453": site_joint_sets,
        "ijms_2024_deduction_if_labels_use_the_full_453": two_labels,
        "ijms_2024_and_salih_conditional_common_subset_counterexamples": possible_same_integer_denominator,
        "robson_2001_abstract": {
            "total": robson_n,
            "purely_in_situ": in_situ,
            "total_minus_pure_in_situ": robson_n-in_situ,
            "common_integer_denominator_for_four_pathology_abstract_fields": sorted(exact_common_denominator),
            "with_follow_up": follow_up,
            "follow_up_coverage_percent": percent(follow_up,robson_n),
            "follow_up_group_local_recurrence_percent": percent(9,54),
            "follow_up_group_lymph_node_metastasis_percent": percent(10,54),
            "follow_up_group_distant_metastasis_or_death_percent": percent(dist_death_union,54),
            "distant_metastasis_count_identified_only_by_union": [0, dist_death_union],
        },
        "zhang_domestic_aggregate_scope": {
            "reported_total": 5,
            "reported_follow_up_years": [1,5],
            "published_local_recurrence_events": 0,
        },
    }
    assert reported_eligible == list(range(350,361))
    assert set(exact_common_denominator) == {62}
    assert site_joint_sets == [351, 431, 434]
    assert all(v["integer_candidate_numerators_over_453"] == [] for v in two_labels.values())
    print(json.dumps(out, indent=2, ensure_ascii=False,sort_keys=True))


if __name__ == "__main__":
    main()
