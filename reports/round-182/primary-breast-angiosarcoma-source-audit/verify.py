"""Clinical aggregate and publication-precision checks; no records or network."""
from decimal import Decimal
from fractions import Fraction as F
import json


def pct(k,n):
    return round(float(F(100*k,n)),12)


def one_decimal_percent_interval(label):
    p = F(label)
    return p-F(1,20), p+F(1,20)


n, rapid_n, other_labels = 16,12,7
rapid_printed_p = "58.3"
p_lo,p_hi = one_decimal_percent_interval(rapid_printed_p)
compatible_count_pairs = [(k,d) for d in range(1,rapid_n+1) for k in range(d+1)
                          if p_lo <= F(100*k,d) < p_hi]
exact_recognition_upper = rapid_n-other_labels
assert compatible_count_pairs == [(7,12)] and exact_recognition_upper == 5
assert round(pct(other_labels,rapid_n),1) == float(rapid_printed_p)
assert pct(exact_recognition_upper,rapid_n) < float(p_lo)

cd34_known, cd34_positive = 9,9
cd34_not_reported = n-cd34_known
conditional_whole_cd34_bound = [
    pct(cd34_positive,n), pct(cd34_positive+cd34_not_reported,n)
]
ki67_n, ki67_over_30 = 8,6
assert pct(ki67_over_30,n) == 37.5 and pct(ki67_over_30,ki67_n) == 75

fudan_n,fudan_observed,fudan_recur_or_met,fudan_dod = 36,27,16,5
fudan_grades = [19,12,5]
assert sum(fudan_grades) == fudan_n
assert round(pct(fudan_recur_or_met,fudan_observed),1) == 59.3
assert round(pct(fudan_dod,fudan_observed),1) == 18.5

quoted_rate = Decimal("6.8")
mery_all = {"radiotherapy_group":[80, 6.8], "non_radiotherapy_group":[26, 1.0]}
mery_in = {"radiotherapy_group":[77, 6.6], "non_radiotherapy_group":[21, 0.8]}
assert Decimal(str(mery_all["radiotherapy_group"][1])) == quoted_rate
assert Decimal(str(mery_in["radiotherapy_group"][1])) != quoted_rate

out={
    "tian_primary_series": {
        "n": n,
        "rapid_pathology_documented": rapid_n,
        "rapid_pathology_other_labels_explicitly_reported": other_labels,
        "printed_rapid_pathology_accuracy_percent": float(rapid_printed_p),
        "other_labels_percent": pct(other_labels,rapid_n),
        "maximum_exact_recognition_count_if_the_same_12": exact_recognition_upper,
        "maximum_exact_recognition_percent_if_the_same_12": pct(exact_recognition_upper,rapid_n),
        "count_pairs_rounding_to_58_3_percent_with_denominator_at_most_12": compatible_count_pairs,
        "imaging_label_positive_controls": {
            "ultrasound_malignant_label_percent": pct(2,14),
            "mammography_malignant_label_percent": pct(4,10),
            "MRI_angiosarcoma_label_percent": pct(2,3)
        },
        "CD34_positive_documented_and_n": [cd34_positive,cd34_known],
        "CD34_unrepresented_in_documented_denominator": cd34_not_reported,
        "CD34_whole_group_compatible_percentage_range_if_unknown_binary": conditional_whole_cd34_bound,
        "Ki67_over_30_count_and_reported_denominator": [ki67_over_30,ki67_n],
        "Ki67_over_30_known_group_percent": pct(ki67_over_30,ki67_n),
        "Ki67_known_above_30_count_divided_by_total_percent": pct(ki67_over_30,n),
        "Ki67_abstract_ge_30_printed_percent": 37.5,
    },
    "mery_table_2": {
        "entire_breast_cancer_cohort": 563155,
        "radiotherapy_group_members": 211027,
        "tian_quoted_annual_rate_per_100000": float(quoted_rate),
        "count_and_rate_per_100000_person_years_angiosarcoma_all_sites": mery_all,
        "count_and_rate_per_100000_person_years_angiosarcoma_in_field": mery_in,
    },
    "fudan_positive_controls": {
        "primary_cases":fudan_n,
        "histologic_grades_low_intermediate_high_counts":fudan_grades,
        "with_available_followup":fudan_observed,
        "local_recurrence_and_or_metastasis_among_followup_percent":
            pct(fudan_recur_or_met,fudan_observed),
        "died_of_disease_among_followup_percent":pct(fudan_dod,fudan_observed),
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
