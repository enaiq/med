#!/usr/bin/env python3
"""Huang 2018: test whether S2 arithmetic moments can aggregate to S1."""
from fractions import Fraction as F
from itertools import product
import json
from math import sqrt
from pathlib import Path

X=json.loads(Path(__file__).with_name("moments-cells.json").read_text(encoding="utf-8"))


def printing_interval(s):
    v=F(s)
    places=len(s.split(".")[1])
    r=F(1,2*10**places)
    return v-r,v+r


def clip(x, r):
    return min(max(x,r[0]),r[1])


def between_min_max(n, ranges):
    """Global extrema of Σ n_i(μ_i−pooled mean)^2 over interval boxes."""
    N=sum(n)
    b=sorted({k for r in ranges for k in r})
    t_options=list(b)
    # Minimizing over t and μ jointly: for any t, clip each μ_i to its interval.
    for a,z in zip(b,b[1:]):
        mid=(a+z)/2
        active=[(k,clip(mid,r)) for k,r in zip(n,ranges) if not r[0]<=mid<=r[1]]
        if active:
            t=sum(k*x for k,x in active)/sum(k for k,_ in active)
            t_options.append(clip(t,(a,z)))
        else:
            t_options.append(mid)
    lo=min(sum(k*(clip(t,r)-t)**2 for k,r in zip(n,ranges)) for t in t_options)
    # Weighted between-group variance is convex; a maximum occurs at a corner.
    vals=[]
    for means in product(*ranges):
        pooled=sum(k*m for k,m in zip(n,means))/N
        vals.append(sum(k*(m-pooled)**2 for k,m in zip(n,means)))
    return lo,max(vals)


def overlap(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])


def report():
    rows=[]
    for name,c in X["cohorts"].items():
        n=[g["n"] for g in c["strata"]]
        N=sum(n)
        for k,o in c["overall"].items():
            a=[g["fields"][k] for g in c["strata"]]
            means=[printing_interval(z["mean"]) for z in a]
            sds=[printing_interval(z["sd"]) for z in a]
            m_candidate=tuple(sum(z*r[i] for z,r in zip(n,means))/N for i in range(2))
            d_min,d_max=between_min_max(n,means)
            v=[]
            for i,d in enumerate((d_min,d_max)):
                v.append((sum((z-1)*r[i]**2 for z,r in zip(n,sds))+d)/(N-1))
            v_printed=[z**2 for z in printing_interval(o["sd"])]
            rows.append({
                "cohort":name,"measure":k,"stratum_sizes":n,
                "printed_mean":o["mean"],"feasible_mean_interval": [round(float(x),6) for x in m_candidate],
                "mean_rounding_intervals_overlap":overlap(m_candidate,printing_interval(o["mean"])),
                "printed_sample_sd":o["sd"],"feasible_sample_sd_interval":[round(sqrt(x),6) for x in v],
                "sample_sd_rounding_intervals_overlap":overlap(v,v_printed),
            })
    print(json.dumps({
        "n_measure_cohort_pairs":len(rows),
        "n_mean_intervals_disjoint":sum(not r["mean_rounding_intervals_overlap"] for r in rows),
        "n_sd_intervals_disjoint":sum(not r["sample_sd_rounding_intervals_overlap"] for r in rows),
        "rows":rows,
    },indent=2,ensure_ascii=False))


report()
