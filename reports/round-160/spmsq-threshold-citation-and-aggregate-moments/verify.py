#!/usr/bin/env python3
"""Recompute public SPMSQ / ULS-8 aggregate constraints without network or participant rows."""
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path


def box(text):
    h = F(1, 2*10**len(text.partition(".")[2]))
    v = F(text)
    return v-h,v+h


def inside(value, bounds):
    return bounds[0] <= value <= bounds[1]


def score_sums(n, mean, support):
    lo, hi = box(mean)
    return range(max(support[0]*n,math.ceil(n*lo)), min(support[1]*n,math.floor(n*hi))+1)


def score_moments(n, mean, sd, support):
    lo,hi=box(sd)
    ans=[]
    for s in score_sums(n,mean,support):
        lower=math.ceil((n-1)*lo**2+F(s*s,n))
        upper=math.floor((n-1)*hi**2+F(s*s,n))
        ans.extend((s,q) for q in range(lower,upper+1) if (q-s)%2==0)
    return ans


def vv_bounds(vals, key=None):
    return [min(vals,key=key),max(vals,key=key)] if vals else []


def show(bounds):
    return [round(math.sqrt(v),10) for v in bounds]


def precision_check(m, ns):
    n,k=sum(ns),len(ns)
    allm,alls=box(m["all_mean"]),box(m["all_sd"])
    allvar=(alls[0]**2,alls[1]**2)
    fr=box(m["f"])
    options=[score_moments(g,x,s,m["scores"]) for g,x,s in zip(ns,m["mean"],m["sd"])]
    # Count only feasible aggregate moments under these necessary constraints, not the datasets.
    mean_only=[]
    mean_and_f=[]
    mean_and_f_population=[]
    all_match=0
    for group in itertools.product(*options):
        s=sum(a for a,b in group)
        if not inside(F(s,n),allm):
            continue
        q=sum(b for a,b in group)
        var_total=q-F(s*s,n)
        sample=var_total/(n-1)
        mean_only.append(sample)
        mids=sum(F(a*a,nn) for (a,b),nn in zip(group,ns))
        between=mids-F(s*s,n)
        within=q-mids
        if within<=0 or not inside(between*(n-k)/((k-1)*within),fr):
            continue
        mean_and_f.append(sample)
        mean_and_f_population.append(var_total/n)
        if inside(sample,allvar):
            all_match+=1
    # Independent route: only the rounded means, the ordinary F and group sizes.
    # Both extrema are deliberately allowed to vary separately across cells.
    marg=[score_sums(g,x,m["scores"]) for g,x in zip(ns,m["mean"])]
    momentless_low=[]
    momentless_high=[]
    for row in itertools.product(*marg):
        s=sum(row)
        if not inside(F(s,n),allm):
            continue
        between=sum(F(a*a,g) for a,g in zip(row,ns))-F(s*s,n)
        momentless_low.append(between*(1+F(n-k,k-1)/fr[1])/(n-1))
        momentless_high.append(between*(1+F(n-k,k-1)/fr[0])/(n-1))
    independent=[min(momentless_low),max(momentless_high)]
    return {
        "per_group_integer_moment_candidates":[len(x) for x in options],
        "integer_aggregate_moments_conditioning_on_total_mean":len(mean_only),
        "integer_aggregate_moments_conditioning_on_total_mean_and_F":len(mean_and_f),
        "integer_aggregate_moments_matching_all_including_total_sample_sd":all_match,
        "sample_sd_bounds_given_total_mean_and_group_moments":show(vv_bounds(mean_only)),
        "sample_sd_bounds_given_total_mean_F_and_group_moments":show(vv_bounds(mean_and_f)),
        "population_sd_bounds_given_total_mean_F_and_group_sample_moments":show(vv_bounds(mean_and_f_population)),
        "integer_group_sum_combinations_using_means_only":len(momentless_low),
        "sample_sd_bounds_using_means_and_F_but_no_group_sds":show(independent),
        "reported_total_sd_rounding_interval":[float(x) for x in alls],
    }


def scope(a):
    assert a["malhotra_roc_errors_lower_threshold"] == 10-a["exclude_correct_strictly_below"]
    z=a["exclude_correct_strictly_below"]
    lo,hi=a["marked_severe_instrument_correct_range"]
    permitted_and_labeled=[v for v in range(11) if v>=z and lo<=v<=hi]
    assert permitted_and_labeled==[5]
    return {
        "correct_answers_where_eligibility_permits_but_severe_band_applies":permitted_and_labeled,
        "ten_items_implied_min_error_count_ineligibility":11-z,
        "cited_singapore_min_error_count":a["malhotra_roc_errors_lower_threshold"],
        "response_percentage":round(float(F(100*a["valid_forms"],a["distributed_forms"])),10),
    }


def main():
    x=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    source=x["nursing"]
    ns=source["n"]
    assert sum(ns)==source["overall_n"]
    rows={name:precision_check(m,ns) for name,m in source["measures"].items()}
    assert rows["SPMSQ"]["integer_aggregate_moments_matching_all_including_total_sample_sd"]==5
    u=rows["ULS-8"]
    assert u["integer_aggregate_moments_matching_all_including_total_sample_sd"]==0
    assert u["integer_aggregate_moments_conditioning_on_total_mean"]==19440
    assert u["integer_aggregate_moments_conditioning_on_total_mean_and_F"]==62
    assert u["sample_sd_bounds_using_means_and_F_but_no_group_sds"][0]>u["reported_total_sd_rounding_interval"][1]
    print(json.dumps({"cluster_table":rows,"nursing_home_threshold":scope(x["nursing_homes"])},ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
