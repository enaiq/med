#!/usr/bin/env python3
"""Offline audit of published aggregate tables; Python standard library."""
from fractions import Fraction as F
from functools import lru_cache
from math import exp, erfc, sqrt
from statistics import NormalDist
import json


def hr_b_fit(hr, b, sign=1):
    hlo, hhi = hr-.005, hr+.005
    blo,bhi=sorted((sign*(b-.005),sign*(b+.005)))
    return exp(blo)<hhi and exp(bhi)>hlo


table2 = [
    ("DFS_sex",.50,-.69), ("OS_sex",.55,-.60),
    ("DFS_age",.98,-.02), ("OS_age",.92,-.09),
    ("DFS_diameter",1.35,-.30), ("OS_diameter",.93,-.08),
    ("DFS_margin",4.07,-1.40), ("OS_margin",5.97,-1.79),
    ("DFS_radiotherapy",.33,-1.11)
]
checks={name: {"reported_hr":hr,"reported_B":b,"same_direction":hr_b_fit(hr,b),
               "reversed_direction":hr_b_fit(hr,b,-1)}
        for name,hr,b in table2}
reversed_only=[name for name,r in checks.items() if not r["same_direction"] and r["reversed_direction"]]
assert reversed_only==["DFS_diameter","DFS_margin","OS_margin"]
assert sum(r["same_direction"] for r in checks.values())==6

z95=NormalDist().inv_cdf(.975)
witness_b,witness_p=-.567,.206
witness_se=abs(witness_b)/NormalDist().inv_cdf(1-witness_p/2)
witness=(exp(witness_b),exp(witness_b-z95*witness_se),exp(witness_b+z95*witness_se))
assert [f"{v:.2f}" for v in witness]==["0.57","0.24","1.37"]

def chi_tail_1(x):
    return erfc(sqrt(x/2))


chi={label:{"stat":v,"p":chi_tail_1(v)} for label,v in [
    ("english_DFS_first_and_OS_third",1.690),("chinese_DFS_first",7.808),
    ("DFS_second",9.907),("DFS_third",2.210),
    ("OS_first",4.410),("OS_second",8.448)
]}
assert round(chi["english_DFS_first_and_OS_third"]["p"],3)==.194
assert [round(chi[k]["p"],3) for k in ["chinese_DFS_first","DFS_second","DFS_third"]]==[.005,.002,.137]

@lru_cache(None)
def km_states(n):
    """Abstract reachable (risk count, fraction) states; never emits trajectories."""
    grid=[set() for _ in range(n+1)]
    grid[n].add(F(1))
    for r in range(n,0,-1):
        grid[r-1].update(grid[r])
        grid[r-1].update(s*F(r-1,r) for s in grid[r])
    return frozenset((r,s) for r,vals in enumerate(grid) for s in vals)


def fmt_range(p, how):
    x=F(p,100) if isinstance(p,int) else F(p)/100
    if how=="nearest":
        return x-F(1,2000), x+F(1,2000)
    elif how=="truncate":
        return x, x+F(1,1000)
    raise ValueError(how)


def matched(n,p,mode):
    lo,hi=fmt_range(p,mode)
    return frozenset((r,s) for r,s in km_states(n) if lo<=s<hi)


def joint(n,p5,p10,mode5="nearest",mode10="nearest"):
    base=matched(n,p5,mode5)
    lo,hi=fmt_range(p10,mode10)
    return {s*t for r,s in base for _,t in km_states(r) if lo<=s*t<hi}


first=matched(12,"88.9","nearest")
s5={p for _,p in first}
r5=max(r for r,_ in first)
assert s5=={F(8,9)} and r5==8
lo10,hi10=fmt_range("15.5","nearest")
target=(lo10/F(8,9),hi10/F(8,9))
ratios={s for _,s in km_states(r5)}
between={s for s in ratios if target[0]<=s<target[1]}
neighbors=(max(s for s in ratios if s<target[0]),min(s for s in ratios if s>=target[1]))
assert len(ratios)==83 and not between and neighbors==(F(6,35),F(7,40))
assert joint(12,"88.9","15.5")==set()
assert joint(12,"88.9","15.5","truncate","truncate")==set()
assert joint(12,"88.9","15.5","nearest","truncate")=={F(7,45)}
assert matched(12,"15.5","nearest")
assert joint(10,"90.0","75.0") and joint(10,"70.0","42.0")
km={
    "later_risk_upper":r5, "fraction_at_year5":str(next(iter(s5))),
    "distinct_remaining_factors":len(ratios), "target_factor_interval":[float(v) for v in target],
    "neighboring_remaining_factors":[str(v) for v in neighbors],
    "joint_nearest_nearest_count":len(joint(12,"88.9","15.5")),
    "joint_truncate_truncate_count":len(joint(12,"88.9","15.5","truncate","truncate")),
    "nearest_then_truncate_compatible_final_fraction":"7/45",
    "positive_controls":{
        "year10_alone_nearest_feasible":bool(matched(12,"15.5","nearest")),
        "R0_no_rt_OS_90_to_75_feasible":bool(joint(10,"90.0","75.0")),
        "R0_no_rt_DFS_70_to_42_feasible":bool(joint(10,"70.0","42.0"))
    }
}
print(json.dumps({
    "yang_2015": {
        "cox":checks,
        "OS_rt_cell_compatible_endpoint_witness":{"B":witness_b,"P":witness_p,"HR_and_endpoints":witness},
        "literal_printed_B_to_HR":exp(-.57), "one_df_chisq":chi,
        "two_df_three_group_os_p":exp(-8.142/2),
        "km":km, "matched_group_sizes":[10,61,12]
    },
    "qin_2010": {
        "whole_5y_labeled_survival": [34,38],
        "margin_subgroups_summed": [4+30,4+34],
        "adjunct_subgroups_summed_numerators_denominator": [2+1,24+14],
        "adjunct_complement_if_deaths": [(24-2)+(14-1),38]
    },
    "kanematsu_2002":{"resected_group_n":11,"post_resection_radiotherapy_n":5,
                      "published_resected_group_survival_without_local_recurrence_5_10y":[91,76]}
}, indent=2, sort_keys=True))
