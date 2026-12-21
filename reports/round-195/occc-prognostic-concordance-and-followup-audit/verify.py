#!/usr/bin/env python3
"""Offline R195 checks; inputs are published group aggregates only."""

from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
from math import erfc, exp, log, sqrt
import json


def rounded_ratio(k,n,places):
    val=Decimal(k)*100/Decimal(n)
    return format(val.quantize(Decimal(10)**(-places),rounding=ROUND_HALF_UP),"f")


def target_pct_candidates(n,targets):
    return [[k for k in range(n+1) if rounded_ratio(k,n,2)==t] for t in targets]


def paired_cohort_grid(total,group1_prints,group2_prints):
    fits=[]
    for n1 in range(1,total):
        n2=total-n1
        c1=target_pct_candidates(n1,group1_prints)
        c2=target_pct_candidates(n2,group2_prints)
        if all(c1+c2):
            fits.append({"group_n":[n1,n2],"eligible_numerators":[c1,c2]})
    return fits


# Wu et al., Table 2 and follow-up Results text.
prs_rows=[[22,6,105],[3,11,142],[45.5,24,66],[25.5,10,57]]
prs_within=[lo<=c<=hi for c,lo,hi in prs_rows]
assert prs_within==[True,False,True,True]
assert sum([32,27,9,6])==74
assert sum([23,7,3,2])==35

# Wu et al., Table 1 ordinary within-/between-group moment aggregation.
ns=[145,41,47,14]
mus=[51.19,51.76,53.26,56.36]
sds=[8.95,8.77,9.28,9.20]
n=sum(ns)
mu=sum(m*k for m,k in zip(mus,ns))/n
sd=sqrt(sum((k-1)*s*s+k*(m-mu)**2 for k,s,m in zip(ns,sds,mus))/(n-1))
assert n==247 and round(mu,2)==51.97 and round(sd,2)==9.04
assert sum(ns[:2])==186 and rounded_ratio(186,247,1)=="75.3"
# If the reported onset median were the same recorded-age field as diagnosis:
# At least 124 readings <=42.5; assign both strata as tightly as possible,
# use minimum 51.965 compatible with printing 51.97, and use unbiased sample SD.
age_bounds_42_as_same_field={
    "min_sample_sd_when_median_at_most_42_5":sqrt(n/(n-1)*124/123)*(51.965-42.5),
    "min_population_sd_when_median_at_most_42_5":sqrt(124/123)*(51.965-42.5),
    "upper_of_printed_sample_sd":9.045,
}
assert age_bounds_42_as_same_field["min_population_sd_when_median_at_most_42_5"]>9.045

# Wu et al., Results after Table 1, conventional log-Wald check.
z95=1.959963984540054
d=.0005
wald_inputs={
    "non_complete_response":(3.226,1.355,6.454),
    "ascites_control":(3.985,1.830,8.676),
    "third_contrast_control":(2.739,1.492,5.030),
}
def logwald(hr,lo,hi):
    def pt(h,l,u):
        se=log(u/l)/(2*z95)
        return erfc(abs(log(h))/se/sqrt(2))
    se=log(hi/lo)/(2*z95)
    all_p=[pt(h,l,u) for h,l,u in product([hr-d,hr+d],[lo-d,lo+d],[hi-d,hi+d])]
    return {"printed_hr_confidence_limits":[hr,lo,hi],
            "log_wald_center":sqrt(lo*hi),
            "center_range_allowing_endpoint_rounding":[sqrt((lo-d)*(hi-d)),sqrt((lo+d)*(hi+d))],
            "printed_hr_rounding_interval":[hr-d,hr+d],
            "se_from_ci_width":se,
            "wald_p_if_printed_hr_and_interval_width_used_together":pt(hr,lo,hi),
            "p_range_allowing_three_input_fields_to_round":[min(all_p),max(all_p)]}
wald={k:logwald(*v) for k,v in wald_inputs.items()}
a=wald["non_complete_response"]
assert a["center_range_allowing_endpoint_rounding"][1]<a["printed_hr_rounding_interval"][0]
assert a["p_range_allowing_three_input_fields_to_round"][0]>.001
assert wald["ascites_control"]["p_range_allowing_three_input_fields_to_round"][1]<.001

# Harbin cohort: different print precision; verify disjoint intervals too.
c_index_external={"abstract_2dp":".75","section_3_4_3dp":".742",
                  "abstract_possible_range":[.745,.755],
                  "main_possible_range":[.7415,.7425],
                  "uncovered_gap_minimum":.745-.7425}
assert c_index_external["uncovered_gap_minimum"]>0
q=Decimal(".01")
assert format(Decimal(".742").quantize(q,rounding=ROUND_HALF_UP),"f")=="0.74"
assert format(Decimal(".757").quantize(q,rounding=ROUND_HALF_UP),"f")=="0.76"

# First Affiliated Hospital of USTC, BMC Cancer 2021.
assert rounded_ratio(17,86,2)=="19.77" and rounded_ratio(17,71,2)=="23.94"
assert rounded_ratio(71,86,2)=="82.56" and rounded_ratio(71,87,2)=="81.61"
assert rounded_ratio(13,49,2)=="26.53"
n_for_follow=[z for z in range(71,1001) if rounded_ratio(71,z,2)=="81.61"]
assert n_for_follow==[87]
one_year_grid=paired_cohort_grid(49,["94.59","97.30"],["33.33","66.67"])
three_year_grid=paired_cohort_grid(28,["78.95","89.47"],["22.22","44.44"])
assert one_year_grid==[{"group_n":[37,12],"eligible_numerators":[[[35],[36]],[[4],[8]]]}]
assert three_year_grid==[{"group_n":[19,9],"eligible_numerators":[[[15],[17]],[[2],[4]]]}]
try:
    date(2020,4,31)
    cutoff_valid=True
except ValueError:
    cutoff_valid=False
assert not cutoff_valid

r={
    "cams_247":{
        "table_2_group_n":[32,27,9,6],
        "table_2_post_recurrence_center_min_max_as_printed":prs_rows,
        "range_condition_center_inside_each_group":prs_within,
        "same_named_group_text_km_median_months":38,
        "same_group_print_center_minus_displayed_lower":3-11,
        "table_1_stage_counts":ns,
        "table_1_age_pooled_mean":mu,
        "table_1_age_pooled_sample_sd":sd,
        "same_age_field_only_median_42_bound":age_bounds_42_as_same_field,
        "results_after_table_1_ordinary_logwald_tests":wald,
    },
    "harbin_101":{
        "seer_training_and_local_validation_n":[1855,101],
        "training_OS_c_index_abstract_main":[.76,.757],
        "external_OS_c_index":c_index_external,
        "external_CSS_c_index_main":.700,
        "external_OS_AUC_1_3_5y_abstract_and_main":[.774,.800,.923],
    },
    "hefei_86":{
        "enrolled":86,"assessed_CA125":71,"reported_normal_CA125_n":17,
        "normal_CA125_percent_with_enrolled_and_tested_n":
            [rounded_ratio(17,86,2),rounded_ratio(17,71,2)],
        "continuous_follow_up_reported_count":71,
        "continuous_follow_up_percent_enrolled_and_other_candidate":
            [rounded_ratio(71,86,2),rounded_ratio(71,87,2)],
        "possible_integer_denominator_for_continuous_follow_up_print_up_to_1000":n_for_follow,
        "reported_counts_observed_more_than_1_3_5_years":[49,28,7],
        "same_follow_up_n_crude_rounding_compatible_grids_at_1_and_3y":
            [one_year_grid,three_year_grid],
        "printed_april_31_valid":cutoff_valid,
    },
}
print(json.dumps(r,indent=2,sort_keys=True))
