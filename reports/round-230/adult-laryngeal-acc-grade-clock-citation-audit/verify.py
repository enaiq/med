#!/usr/bin/env python3
"""R230: aggregate checks using only fields printed in the two original publications."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import prod

D = Decimal
def percentage(k, n):
    return D(100)*D(k)/D(n)

def print_one(x):
    return str(x.quantize(D("0.1"),rounding=ROUND_HALF_UP))

def count_line(k,n,printed):
    pct = percentage(k,n)
    return {
        "published_numerator":k,"published_denominator":n,
        "published_percent":printed,"replayed_nearest_one_decimal_percent":print_one(pct),
        "replayed_unrounded_percent":str(pct.quantize(D("0.00000001"))),
        "possible_integer_denominators_up_to_100_for_printed_rate": [
            d for d in range(k,101) if print_one(percentage(k,d)) == printed
        ]
    }

n = 30
site_counts = [23,4,3]
published_site_percent = ["76.7","13.3","10.0"]
site_check = [print_one(percentage(k,n)) for k in site_counts]
grade_one = count_line(14,30,"45.2")
high_grade_transformation = count_line(3,30,"30.0")
assert sum(site_counts) == n and site_check == published_site_percent
assert grade_one["possible_integer_denominators_up_to_100_for_printed_rate"] == [31]
assert high_grade_transformation["possible_integer_denominators_up_to_100_for_printed_rate"] == [10]
assert grade_one["replayed_nearest_one_decimal_percent"] == "46.7"
assert high_grade_transformation["replayed_nearest_one_decimal_percent"] == "10.0"

time = 36
min_of_printed_death_survival = 50
published_km = D("95.5")
assert min_of_printed_death_survival > time
# On a common origin and death set, no death factor contributes by month 36.
empty_product_survival_percent = D(100)*prod(())
gap = empty_product_survival_percent-published_km
rounding_robust_gap = empty_product_survival_percent-(published_km+D("0.05"))
assert gap == D("4.5") and rounding_robust_gap == D("4.45")

out = {
    "Tongren": {
        "doi":"10.1007/s00432-026-06449-1",
        "cohort_n":n,"age_range_years":[20,76],
        "origin_labels":["subglottic","supraglottic","post-cricoid"],
        "origin_counts":site_counts, "origin_printed_percent":published_site_percent,
        "origin_replayed_percent":site_check, "laryngeal_subsite_count":sum(site_counts[:2]),
        "grade_1":grade_one,"high_grade_transformation":high_grade_transformation,
        "conditional_common_OS_origin_and_events": {
            "horizon_months":time,"printed_deceased_group_count":6,
            "printed_deceased_survival_range_months":[50,118],
            "lower_bound_interpretation":"50 months as printed, per common-clock condition",
            "published_36_month_percent":str(published_km),
            "empty_product_percent":str(empty_product_survival_percent),
            "point_gap_percentage_points":str(gap),
            "conservative_gap_after_one_decimal_rounding":str(rounding_robust_gap)
        }
    },
    "referenced_value_trace": {
        "discussion_approx_5_year_survival_percent_in_HGT_context":"38.7",
        "mur_doi":"10.1177/0145561320970691",
        "mur_population":"adult SEER primary laryngeal ACC",
        "mur_high_histologic_grade_5_year_DSS_percent":"38.7",
        "mur_high_histologic_grade_5_year_OS_percent":"35.7",
        "shared_numerical_value":True,
        "citation_role":"Mur is one of three works cited in the discussion sentence"
    }
}
print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))
