#!/usr/bin/env python3
"""Recompute public aggregate ratios, support bounds and provenance sums."""
from fractions import Fraction as F
from math import ceil, sqrt
import json


def interval(target, digits):
    p=F(target)
    h=F(1,2*10**digits)
    return p-h,p+h


def denominations(num,p,precision,capacity):
    lo,hi=interval(p,precision)
    return [n for n in range(num,capacity+1) if lo<=F(100*num,n)<hi]


def rate(num,n):
    return float(F(100*num,n))


mu_low,mu_max=interval("1.01",2)
sd_low,sd_hi=interval("0.15",2)
m=mu_max-1
n=20
long_short={
    "n_benign": n,
    "mean_upper_allowing_rounding": float(mu_max),
    "published_sd_lower_allowing_rounding": float(sd_low),
    "sample_sd_max_n20": sqrt(n)*float(m),
    "sample_sd_max_n21_sensitivity": sqrt(21)*float(m),
    "sample_sem_max": float(m),
    "mean_min_if_n20_and_sd_lower": 1+float(sd_low)/sqrt(n),
    "minimum_n_from_rounded_mean_and_sd": ceil((sd_low/m)**2)
}
assert long_short["sample_sd_max_n20"]<float(sd_low)
assert long_short["sample_sd_max_n21_sensitivity"]<float(sd_low)
assert long_short["minimum_n_from_rounded_mean_and_sd"]==94
assert mu_low>1


def witness_range(n,low,high,mean):
    """Continuous aggregate feasibility check, outputs only SD envelopes."""
    short=(n*mean-low-high)/(n-2)
    ss_min=(low-mean)**2+(high-mean)**2+(n-2)*(short-mean)**2
    full=(n*(mean-low))/(high-low)
    high_count=full.numerator//full.denominator
    residual=n*(mean-low)-high_count*(high-low)
    mixed_count=int(residual>0)
    low_count=n-high_count-mixed_count
    ss_max=high_count*(high-mean)**2+low_count*(low-mean)**2
    if mixed_count:
        ss_max+=(low+residual-mean)**2
    assert low_count>0 and high_count>0
    return sqrt(ss_min/(n-1)),sqrt(ss_max/(n-1))


ct_low,ct_high=witness_range(20,F(27),F(54),F("38.60"))
assert ct_low<8.21<ct_high
long_short["adjacent_CT_sd_feasible_bounds"]=[ct_low,ct_high]
long_short["adjacent_CT_published_sd"]=8.21
long_short["enhancement_partition_count"]=10+10

fang={
    "new_institutional_cases":1, "literature_cases":56,"nominal_total":57,
    "reported_female_count":35,"reported_female_percent":64.1,
    "actual_female_percent_if_n57":rate(35,57),
    "reported_male_count":22,"reported_male_percent":35.9,
    "actual_male_percent_if_n57":rate(22,57),
    "potential_denominators_35_of_64p1":denominations(35,"64.1",1,57),
    "potential_denominators_22_of_35p9":denominations(22,"35.9",1,57),
    "female_to_male_ratio":float(F(35,22)),
    "same_article_pain_percent":rate(35,57),
    "site_partition_sum":53+3+1,
    "subtypes_sum":54+3,
    "eligible_follow_up_count":15,
    "fraction_of_group_with_follow_up":float(F(15,57))
}
assert fang["potential_denominators_35_of_64p1"]==[]
assert fang["potential_denominators_22_of_35p9"]==[]

review=[1,12,52,31,13,5,57,6,10,7,11,5]
assert sum(review)==210
vascular={
    "local_n":15,"local_vascular_pos":5,"printed_local_percent":20,
    "recalculated_local_percent":rate(5,15),
    "literature_n":16,"literature_vascular_pos":6,
    "joint_denominator":31,"joint_positive_confirmed":5+6,
    "local_nerve_pos_rate_positive_control":rate(6,15),
    "local_spindle_pos_rate_positive_control":rate(3,15),
    "full_follow_up_local":12,"riskset_for_severe_atypia":27,
    "riskset_for_atypical_mitosis":20
}
print(json.dumps({
    "ct_diameter_ratio":long_short,
    "fang_review_57":fang,
    "subsequent_review_reported_columns_total":sum(review),
    "subsequent_review_fang_nested_column":57,
    "subsequent_review_selected_comparator_columns":{
        "Yan":5,"Lee":13,"Miettinen":31
    },
    "por_2022":vascular,
    "taizhou_2017_aggregate_expression":{
        "gastric_glomus_positive_total":[5,6], "gastric_NET_positive_total":[7,7]
    }
},indent=2,sort_keys=True))
