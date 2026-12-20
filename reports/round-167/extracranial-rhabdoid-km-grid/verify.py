#!/usr/bin/env python3
"""Group-level Kaplan–Meier grids and interval bounds; no clinical rows."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import ceil, prod, sqrt
import json

def nearest(x,k,scale=1000):
    return Q(2*k-1,2*scale)<=x<Q(2*k+1,2*scale)

@lru_cache(maxsize=None)
def grid(n):
    if n==0:
        return {Q(1)}
    previous=grid(n-1)
    return previous | {Q(n-1,n)*x for x in previous}

def windows(n,k):
    return sorted(v for v in grid(n) if nearest(v,k))

def gap(n,k):
    tick=Q(k,1000)
    g=grid(n)
    lower=max((x for x in g if x<tick),default=None)
    upper=min((x for x in g if x>tick),default=None)
    return [str(lower),str(upper)]


small_grid=sorted(grid(5))
assert len(small_grid)==15
assert all(not windows(n,k) for n in range(1,6) for k in [353,314])
first_fit={k:next(n for n in range(1,18) if windows(n,k)) for k in [353,314]}
assert first_fit[353]==12
os_witness=[12,11,9,7,6,3]
os_value=prod(Q(r-1,r) for r in os_witness)
assert nearest(os_value,353)
ef_max=max(first_fit.values())
def matches_sequence(n,k,max_events=None):
    matches=[]
    for events in range(min(n,n if max_events is None else max_events)+1):
        for rs in combinations(range(1,n+1),events):
            value=prod((Q(r-1,r) for r in rs),start=Q(1))
            if nearest(value,k):
                matches.append(dict(risk_sets=list(reversed(rs)),survival=str(value),numeric=float(value)))
    return matches
ef_witness=matches_sequence(first_fit[314],314)

Z=1.959963984540054
eps=Q(1,2000)
def min_wald_n(point,lo,hi,n=5):
    point,lo,hi=[Q(x,1000) for x in (point,lo,hi)]
    var_witness=min(x*(1-x) for x in (point-eps,point+eps))
    half_max=(hi+eps-(lo-eps))/2
    lower_n=Z*Z*float(var_witness)/(float(half_max)**2)
    return dict(max_half_width_rounded=float(half_max),minimum_n_unrounded=lower_n,
                minimum_integer_n=ceil(lower_n),
                lower_normal_half_width_if_n5=Z*sqrt(float(var_witness)/n))

ib={key:min_wald_n(*row) for key,row in {"OS":[353,47,658],"EFS":[314,153,474]}.items()}
assert [x["minimum_integer_n"] for x in ib.values()]==[10,32]

feng_os=matches_sequence(10,788,max_events=2)
feng_efs=matches_sequence(10,686)
assert feng_os==[dict(risk_sets=[10,8],survival="63/80",numeric=.7875)]

# Synthetic comparison: groups A and B each start with 10.
# Five early B deaths, then eight A censors, then one A death.
simpson_control=dict(stratum_a=float(Q(1,2)),stratum_b=float(Q(1,2)),
                     unstratified=float(Q(15,20)*Q(6,7)))

result=dict(
 beijing=dict(group_sizes=[24,5,14],pooled_size=43,renal=24,extrarenal_non_CNS=19,
               partial_excision=dict(three_year_OS=.353,three_year_EFS=.314,
                   candidate_grid_n5=[str(x) for x in small_grid],nearest_grid_for_OS=gap(5,353),
                   nearest_grid_for_EFS=gap(5,314),first_n_rate_candidates=first_fit,
                   first_OS_riskset_witness=dict(risk_sets=os_witness,survival=str(os_value),numeric=float(os_value)),
                   first_EFS_riskset_witnesses=ef_witness,
                   linear_greenwood_intervals=ib),
               biopsy_group_positive_check=dict(risk_sets=[3,2],survival="1/3",matches_reported=True)),
 nanjing=dict(li_2024_n=21,feng_2024_n=10,li_lower_age_months=3,feng_lower_age_months=1,
              feng_OS_open_grids_under_two_total_deaths=feng_os,
              feng_EFS_rate_compatible_example=feng_efs[:2]),
 synthetic_unstratified_survival_control=simpson_control)
assert nearest(Q(1,3),333)
print(json.dumps(result,indent=2,sort_keys=True))

