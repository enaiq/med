"""Offline checks of two published aggregate trigeminal recurrence cohorts."""
import json, math
from fractions import Fraction

def halfup_fraction_match(target,k,n):
    """Printed percent x.xx converted into integer basis point target."""
    gap=2*(10000*k-target*n)
    return -n<=gap<n

def candidates(target,n):
    p=target*n//10000
    return [k for k in (p,p+1) if 0<=k<=n and halfup_fraction_match(target,k,n)]

def truncation_match(target,k,n):
    return target*n<=10000*k<(target+1)*n

def truncate_candidates(target,n):
    p=target*n//10000
    return [k for k in (p,p+1) if 0<=k<=n and truncation_match(target,k,n)]

def smallest_denominator(targets):
    for n in range(1,10001):
        k=[candidates(t,n) for t in targets]
        if all(k):
            return [n,[v[0] for v in k]]
    raise ValueError(targets)

def normal_p(z):
    return math.erfc(abs(z)/math.sqrt(2))

def wald_p(w):
    return math.erfc(math.sqrt(w/2))

def intersects(a,b,c,d):
    return max(a,c)<min(b,d)

h=.0005
se=(3866,6320,8340)
sp=(7851,7746,7481)
auc=(553,750,861)
rates={
    "endpoint_denominators":[56,241],
    "reported_rate_basis_points":[list(se),list(sp)],
    "n56_event_count_candidates":[candidates(x,56) for x in se],
    "n241_nonevent_count_candidates":[candidates(x,241) for x in sp],
    "truncation_n56_event_count_candidates":[truncate_candidates(x,56) for x in se],
    "truncation_n241_nonevent_count_candidates":[truncate_candidates(x,241) for x in sp],
    "common_smallest_event_denominator_and_counts":smallest_denominator(se),
    "common_smallest_nonevent_denominator_and_counts":smallest_denominator(sp),
    "nearest_integer_rate_percent_se":[100*round(t*56/10000)/56 for t in se],
    "nearest_integer_rate_percent_sp":[100*round(t*241/10000)/241 for t in sp],
    "AUC_half_concordance_n_grid":[sum(-56*241 <= 1000*k-2*56*241*t < 56*241 for k in range(2*56*241+1)) for t in auc],
}
assert rates["common_smallest_event_denominator_and_counts"]==[807,[312,510,673]]
assert rates["common_smallest_nonevent_denominator_and_counts"]==[1433,[1125,1110,1072]]
assert all(not v for v in rates["n56_event_count_candidates"]+rates["n241_nonevent_count_candidates"])
assert all(rates["AUC_half_concordance_n_grid"])

rows=[
    ("disease_duration",.411,.243,2.861,.104,1.508,.937,2.429,(145,34,152,22)),
    ("multiple_compression",.611,.261,5.480,.019,1.842,1.105,3.073,(122,33,175,23)),
    ("severe_baseline_pain",.539,.219,6.057,.000,1.714,1.116,2.633,(121,34,176,22)),
    ("root_length",-.472,.214,4.865,.038,.624,.410,.949,None),
    ("atrophy",.814,.303,7.217,.000,2.257,1.246,4.087,None),
    ("intercept",1.220,.411,8.811,.000,3.387,1.514,7.580,None),
]
model={}
max_sum_w=56*(1-56/297)
for name,b,s,w,p,o,lo,hi,g in rows:
    abs_b=abs(b)
    wmin,wmax=((abs_b-h)/(s+h))**2,((abs_b+h)/(s-h))**2
    z={
        "published":[b,s,w,p,o,lo,hi],
        "exp_B":math.exp(b),
        "exp_B_with_rounding_matches":intersects(math.exp(b-h),math.exp(b+h),o-h,o+h),
        "Wald_from_B_SE":(b/s)**2,
        "Wald_range_from_B_SE_rounding":[wmin,wmax],
        "Wald_from_B_SE_with_rounding_matches":intersects(wmin,wmax,w-h,w+h),
        "Wald_df1_P":wald_p(w),
        "Wald_df1_with_rounding_matches_P":intersects(wald_p(w+h),wald_p(w-h),max(0,p-h),p+h),
    }
    if g:
        n1,k1,n0,k0=g
        assert n1+n0==297 and k1+k0==56
        u1=Fraction(k1*(n1-k1),n1)
        u0=Fraction(k0*(n0-k0),n0)
        imax=float(u0*u1/(u0+u1))
        z.update({
            "groups_n_events":g,
            "conditional_unadjusted_info_max_after_intercept":imax,
            "conditional_model_SE_min":1/math.sqrt(imax),
            "conditional_two_sided_P_min_with_B_rounding":normal_p((abs_b+h)*math.sqrt(imax)),
            "conditional_log_Wald_CI_SE_upper_from_rounding":math.log((hi+h)/(lo-h))/3.92,
        })
        assert z["conditional_model_SE_min"]>s+h
        assert z["conditional_model_SE_min"]>z["conditional_log_Wald_CI_SE_upper_from_rounding"]
    model[name]=z
assert all(z["Wald_from_B_SE_with_rounding_matches"] and z["exp_B_with_rounding_matches"] for z in model.values())
assert [k for k,z in model.items() if z["Wald_df1_with_rounding_matches_P"]]==["multiple_compression"]

def two_by_two(a,b,c,d):
    n=a+b+c+d
    det=a*d-b*c
    den=(a+b)*(c+d)*(a+c)*(b+d)
    x=n*det**2/den
    y=n*max(abs(det)-n/2,0)**2/den
    row=a+b
    pos=a+c
    weights=[math.comb(pos,i)*math.comb(n-pos,row-i) for i in range(max(0,row-(n-pos)),min(pos,row)+1)]
    seen=math.comb(pos,a)*math.comb(n-pos,b)
    return {
        "cells":[a,b,c,d], "pearson_chi2":x, "pearson_df1_p":wald_p(x),
        "yates_chi2":y, "yates_df1_p":wald_p(y),
        "fisher_probability_ordered_p":float(Fraction(sum(t for t in weights if t<=seen),math.comb(n,row))),
    }

j=two_by_two(21,192,15,172)
j.update({"female_percent_exact":2100/213,"male_percent_exact":1500/187,
          "published_female_abstract_percent":9.4,"published_female_table_percent":9.9,
          "published_chi2":15.321,"published_p":.043,"p_from_published_chi2_df1":wald_p(15.321),
          "whole_24_month_events":[36,400],"whole_24_month_event_rate":36/400,
          "compression_status_rate_controls_percent":[3400/395,200/5]})
assert round(j["female_percent_exact"],1)==j["published_female_table_percent"]
print(json.dumps({
    "qingdao_table2":rates,
    "qingdao_table4":model,
    "qingdao_unconditional_binary_information_SE_bound_given_297_and_56":2/math.sqrt(max_sum_w),
    "jining_table1_sex":j,
}, ensure_ascii=False, indent=2))
