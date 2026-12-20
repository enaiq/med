"""Offline public aggregate checks. Python standard library. No patient rows."""
from fractions import Fraction
import json


def pct(k,n):
    return round(float(Fraction(100*k,n)),12)


wc_n=27
abnormal_bleeding=14
dysmenorrhea=2
incidental=12
printed_label_total=abnormal_bleeding+dysmenorrhea+incidental
assert printed_label_total==28
symptom_pool_max_if_incidental_disjoint=wc_n-incidental
intersection_lower_if_incidental_disjoint=max(
    0,abnormal_bleeding+dysmenorrhea-symptom_pool_max_if_incidental_disjoint
)
assert intersection_lower_if_incidental_disjoint==1
assert round(pct(abnormal_bleeding,wc_n),2)==51.85
assert round(pct(dysmenorrhea,wc_n),2)==7.41
assert round(pct(incidental,wc_n),2)==44.44


zju_initial,zju_imt,zju_without_endpoints = 9615,38,37
assert round(pct(zju_imt,zju_initial),1)==0.4
assert round(pct(zju_without_endpoints,zju_imt))==97


out={
    "west_china_label_margin_check": {
        "n":wc_n,
        "reported_abnormal_bleeding_dysmenorrhea_incidental": [
            abnormal_bleeding,dysmenorrhea,incidental
        ],
        "reported_label_sum":printed_label_total,
        "excess_over_n_if_mutually_exclusive":printed_label_total-wc_n,
        "minimum_number_with_multiple_labels_if_same_n":1,
        "symptom_pool_max_if_incidental_is_disjoint":symptom_pool_max_if_incidental_disjoint,
        "overlap_bounds_for_two_symptoms_if_incidental_disjoint":[
            intersection_lower_if_incidental_disjoint,min(abnormal_bleeding,dysmenorrhea)
        ],
        "percent_by_label_independently_at_reported_n":[
            pct(abnormal_bleeding,wc_n),pct(dysmenorrhea,wc_n),pct(incidental,wc_n)
        ],
    },
    "zhejiang_reclassification_positive_control": {
        "initial_leiomyoma_labeled_n":zju_initial,
        "leiomyoma_like_uterine_IMT_n":zju_imt,
        "reclassification_percent":pct(zju_imt,zju_initial),
        "reported_group_without_recurrence_or_metastasis_n":zju_without_endpoints,
        "no_recurrence_or_metastasis_labeled_percent":pct(zju_without_endpoints,zju_imt),
    },
    "citation_role": {
        "percentages_in_west_china_introduction_and_cited_review": [0.1,10,14],
        "pregnancy_label_has_public_denominator_in_quoted_sentence_or_abstract":False,
        "separate_pregnancy_associated_case_series_n":8,
        "population_incidence_estimated_in_this_audit":False,
    },
}
print(json.dumps(out,ensure_ascii=False,indent=2))
