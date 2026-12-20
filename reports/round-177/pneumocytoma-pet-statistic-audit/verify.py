#!/usr/bin/env python3
"""Inferential compatibility of published aggregates only; no network/data reads."""
from math import asin, atan, cos, erfc, pi, sin, sqrt
import json


def rnd(x):
    return round(x, 11)


def cos_tail_integer(m, theta):
    if m == 0:
        return pi/2-theta
    if m == 1:
        return 1-sin(theta)
    a,b=pi/2-theta,1-sin(theta)
    u,v=sin(theta),cos(theta)
    for k in range(2,m+1):
        value=((k-1)*(b if k%2 else a)-u*v**(k-1))/k
        if k%2:
            b=value
        else:
            a=value
    return b if m%2 else a


def integral_once(f,a,b):
    c=(a+b)/2
    return (b-a)*(f(a)+4*f(c)+f(b))/6


def adaptive(f,a,b,target,depth=22):
    estimation=integral_once(f,a,b)
    def split(a,b,whole,tol,remaining):
        c=(a+b)/2
        left,right=integral_once(f,a,c),integral_once(f,c,b)
        delta=left+right-whole
        if remaining<=0 or abs(delta)<=15*tol:
            return left+right+delta/15
        return split(a,c,left,tol/2,remaining-1)+split(c,b,right,tol/2,remaining-1)
    return split(a,b,estimation,target,depth)


def t_two_sided(df,t):
    q=atan(abs(t)/sqrt(df))
    if df==int(df):
        return cos_tail_integer(int(df)-1,q)/cos_tail_integer(int(df)-1,0)
    f=lambda u:max(0,cos(u))**(df-1)
    return adaptive(f,q,pi/2,1e-13)/adaptive(f,0,pi/2,1e-13)


def corr_pair(n,k,r):
    df=n-k-2
    return t_two_sided(df,r*sqrt(df/(1-r*r)))


def p_method(n,m,diff,sd1,sd2):
    df=n+m-2
    pooled=((n-1)*sd1**2+(m-1)*sd2**2)/df
    t_pooled=diff/sqrt(pooled*(1/n+1/m))
    a,b=sd1**2/n,sd2**2/m
    df_welch=(a+b)**2/(a*a/(n-1)+b*b/(m-1))
    t_welch=diff/sqrt(a+b)
    return t_pooled,t_two_sided(df,t_pooled),t_welch,df_welch,t_two_sided(df_welch,t_welch)


def find_corr_threshold():
    lo,hi=.5,.8
    for _ in range(55):
        mid=(lo+hi)/2
        if corr_pair(19,0,mid) >= .001:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2


def run():
    rounding=[.505,.510,.515]
    min_sizes=[next(n for n in range(3,100) if corr_pair(n,0,r)<.001)
               for r in rounding]
    cases = [(9,13),(9,14),(10,13)]
    p=[p_method(n,m,2.92,3.63,1.18) for n,m in cases]

    # For each allowed group size, maximal t uses maximal difference and minimal SDs.
    allocations = [(a,b) for a in range(2,11) for b in range(2,15)
                   if a+b<=23 and (a<=9 or b<=13)]
    robust=[]
    for a,b in allocations:
        df=a+b-2
        d=2.93
        v=((a-1)*3.625**2+(b-1)*1.175**2)/df
        t=d/sqrt(v*(1/a+1/b))
        robust.append((t_two_sided(df,t),t))
    minimum_t_model,max_t= min(v[0] for v in robust),max(v[1] for v in robust)
    normal_floor=erfc(max_t/sqrt(2))

    assert min_sizes==[40,39,38]
    assert all(value[1]>.0025 and value[4]>.0025 for value in p)
    assert minimum_t_model/2>.0025 and normal_floor>.0025
    assert round(corr_pair(23,0,.518),3)==.011 and round(.518**2,3)==.268

    return {
      "Xinqiao_partial_Pearson":{
        "report_total_and_PET_count":[55,19],
        "printed_r_rounding_envelope":rounding,
        "two_sided_p_at_n19_k0":[rnd(corr_pair(19,0,r)) for r in rounding],
        "one_sided_p_n19_r_upper_k0":rnd(corr_pair(19,0,rounding[-1])/2),
        "two_sided_p_n19_at_r_upper_with_one_control":rnd(corr_pair(19,1,.515)),
        "first_n_where_two_sided_p_is_below_.001_no_controls":min_sizes,
        "minimum_r_at_n19_k0_to_reach_.001":rnd(find_corr_threshold()),
        "hypothetical_r_squared_label_p_n19_k0":rnd(corr_pair(19,0,sqrt(.51))),
      },
      "Tianjin_independent_symptom_group_t_replay":{
        "group_sizes":[list(x) for x in cases],
        "pooled_t":[rnd(v[0]) for v in p],
        "pooled_two_sided_p":[rnd(v[1]) for v in p],
        "Welch_t":[rnd(v[2]) for v in p],
        "Welch_df":[rnd(v[3]) for v in p],
        "Welch_two_sided_p":[rnd(v[4]) for v in p],
        "conservative_size_and_rounding_sweep_pair_count":len(allocations),
        "minimum_pooled_two_sided_p_over_sweep":rnd(minimum_t_model),
        "minimum_pooled_one_sided_p_over_sweep":rnd(minimum_t_model/2),
        "two_sided_normal_tail_floor_at_maximum_t":rnd(normal_floor),
      },
      "Tianjin_lesion_correlation_positive_control":{
        "patients_lesions":[22,23],
        "published_pearson_r":.518,
        "r_squared":rnd(.518**2),
        "p_for_22":rnd(corr_pair(22,0,.518)),
        "p_for_23":rnd(corr_pair(23,0,.518)),
      },
    }


if __name__ == "__main__":
    print(json.dumps(run(), sort_keys=True, indent=2, ensure_ascii=False))
