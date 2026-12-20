#!/usr/bin/env python3
"""Only published aggregates; offline and without external dependencies."""
from fractions import Fraction as F
from math import comb, erfc, sqrt
import json


def rounding_bounds(s, places=0):
    h = F(1, 2 * 10**places)
    return F(s) - h, F(s) + h


def matches(value, target, places=0):
    l, u = rounding_bounds(target, places)
    return l <= value < u


def percentage(k, n, d):
    s = F(100 * 10**d * k, n) + F(1, 2)
    b = s.numerator // s.denominator
    return str(b) if d == 0 else f"{b // 10**d}.{b % 10**d:0{d}d}"


def denominators(k, p, dp, nmax):
    return [n for n in range(max(1, k), nmax + 1)
            if matches(F(100*k,n), p, dp)]


def attainable_mean(n, score_cap, val):
    return any(matches(F(i,n), val, 2) for i in range(score_cap*n + 1))


def two_by_two(a,b,c,d):
    n=a+b+c+d
    div=(a+b)*(c+d)*(a+c)*(b+d)
    jac=abs(a*d-b*c)
    pear=n*jac**2/div
    yates=n*max(0,jac-n/2)**2/div
    k=a+c
    m=a+b
    grid=[(i,comb(k,i)*comb(n-k,m-i)) for i in range(max(0,m-n+k),min(k,m)+1)]
    target=next(w for i,w in grid if i==a)
    f=F(sum(w for _,w in grid if w<=target),comb(n,m))
    return {"pearson_p":erfc(sqrt(pear/2)), "yates_p":erfc(sqrt(yates/2)),
            "fisher_two_sided_p":float(f)}


# Integer percentage readings re-expressed as probability envelopes.
cs4_max=rounding_bounds("60")[1]/100
s3_max=rounding_bounds("94")[1]/100
s10_min=rounding_bounds("62")[0]/100
s9_max=cs4_max*s3_max
gap=s10_min-s9_max
cs_required_min=s10_min/s3_max
assert gap == F(1731,40000)
assert s10_min>cs4_max>s9_max

survival={
    "cohort_enrolled":122, "death_before_minimum_followup":2,
    "lost_before_minimum_followup":5, "analyzed":115,
    "full_surgery_origin_at_1_year_max":float(F(120,122)),
    "S9_max": float(s9_max), "S10_min": float(s10_min),
    "gap_min_percentage_points":float(100*gap),
    "CS5_at_year4_min_from_S10_and_S3":float(cs_required_min),
    "published_year5_positive_controls":{
        "prior_surgery_10y_div_5y_percent":float(F(43,64)*100),
        "no_prior_surgery_10y_div_5y_percent":float(F(64,90)*100)
    }
}

def min_sd(n, k, mean_max):
    return float(9-mean_max)*sqrt(k/(n-k))

_,mean_upper=rounding_bounds("7.06",2)
_,sd_upper=rounding_bounds("1.69",2)
ns=[n for n in range(1,21) if attainable_mean(n,9,"7.06")]
if_missing=[min_sd(n,max(0,13-(20-n)),mean_upper) for n in ns]
all_twenty_lower=min_sd(20,13,mean_upper)
assert ns==[16,17,18]
assert all_twenty_lower>float(sd_upper) and min(if_missing)>float(sd_upper)

rows=[
    ("bilateral_S1",16,["5.33","3.67","1.67","10.67"]),
    ("bilateral_S2",20,["6.20","4.90","5.10","16.20"]),
    ("unilateral_S2",15,["6.25","4.25","4.00","14.50"]),
    ("bilateral_S3",20,["7.63","7.06","7.31","22.00"]),
    ("unilateral_S3",16,["7.00","6.67","7.00","20.67"])
]
mean_cells={label: [attainable_mean(n,9 if i<3 else 27,m)
             for i,m in enumerate(ms)] for label,n,ms in rows}
assert all(mean_cells["bilateral_S2"])
assert all(not all(bools) for k,bools in mean_cells.items() if k!="bilateral_S2")
functional={
    "table4_survivors":91, "table4_bilateral_S3_n":20,
    "published_full_group_max_score_count":13,
    "score_means_feasible_n_at_printed_precision":ns,
    "full_group_population_sd_min":all_twenty_lower,
    "subset_population_sd_min_favoring_missing_top_scores":min(if_missing),
    "printed_sd_max_with_rounding":float(sd_upper),
    "mean_cells_compatible_at_printed_n":mean_cells,
    "total_22_out_of_27_normalization_percent":float(F(22,27)*100)
}

prior=two_by_two(25,43,28,19)
prior.update({
    "first_surgery_recurrence_percent":percentage(25,68,2),
    "first_surgery_no_recurrence_percent":percentage(43,68,2)
})
assert percentage(25,68,0)=="37" and percentage(43,68,0)=="63"
native={
    "cohort_n":68,"procedures":104,"first_treatment_at_center":48,
    "first_treatment_margin_counts":[4,21,23],
    "first_treatment_margin_percents_recalculated":[percentage(x,48,1) for x in [4,21,23]],
    "recurrence_denominators_for_34_at_81p0_and_8_at_36p4":[
        denominators(34,"81.0",1,104),denominators(8,"36.4",1,104)
    ]
}
assert native["recurrence_denominators_for_34_at_81p0_and_8_at_36p4"]==[[42],[22]]
print(json.dumps({
    "ji_survival":survival,"ji_function":functional,
    "ji_table3_prior_surgery_counts_test_counterchecks":prior,
    "zhang_domestic_aggregate":native
},indent=2,sort_keys=True))
