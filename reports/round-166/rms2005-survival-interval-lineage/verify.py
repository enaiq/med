#!/usr/bin/env python3
"""Deterministic verification using only printed public aggregate fields."""
from fractions import Fraction
from functools import lru_cache
from math import erfc, exp, sqrt
from pathlib import Path
import json

x=json.loads(Path(__file__).with_name("source-values.json").read_text())
p=x["xiangya"]

def F(z): return Fraction(str(z))

def outside(cell):
    v,l,h=map(F,cell)
    # Printed display has 1 decimal place. Difference uses most favorable independent rounding.
    return (v-h-F(".10")) if v>h else (l-v-F(".10")) if v<l else Fraction(0)

@lru_cache(None)
def compatible_event_counts(n,v):
    a,b=F(v)-F(".05"),F(v)+F(".05")
    hit=set()
    def dfs(r,s,k):
        if s<a: return
        if a<=s<b: hit.add(k)
        # Tied events telescope into consecutive factors at y, y-1, ...;
        # strictly decreasing risk sizes thus cover ties and separated risk times.
        for y in range(r,1,-1):
            dfs(y-1,s*Fraction(y-1,y),k+1)
    dfs(n,F(100),0)
    return tuple(sorted(hit))

tas=p["table2"]
both=p["total"]+tas
gaps=[outside(cell) for _,_,*cells in both for cell in cells]
assert len(gaps)==44 and min(gaps)==F("15.6")
assert all(cell[0]>cell[2] for _,_,*cells in both for cell in cells)
assert all(compatible_event_counts(n,c[0]) for _,n,*cells in both for c in cells)

def chi_p(chi,df):
    if df==1: return erfc(sqrt(chi/2))
    if df==2: return exp(-chi/2)
    raise ValueError(df)
def tests(label,df,pair):
    chi,v=pair
    pl,ph=chi_p(chi+.0005,df),chi_p(max(0,chi-.0005),df)
    return [label, min(ph,v+.0005)>max(pl,v-.0005)]
t=[tests(label+":"+ep,df,b)
   for label,df,o,e in p["logrank_printed"] for ep,b in [("OS",o),("EFS",e)]]
assert len(t)==20 and all(ti[1] for ti in t)

def event_count_for_partition(part,idx):
    counts={0}
    for _,n,*cells in part:
        counts={a+b for a in counts for b in compatible_event_counts(n,cells[idx][0])}
    return counts
ptr=0
parts=[]
for step in p["partition_sizes"]:
    part=tas[ptr:ptr+step]
    assert sum(r[1] for r in part)==20
    parts.append(part)
    ptr+=step
assert ptr==len(tas)
by_endpoint=[[event_count_for_partition(part,i) for part in parts] for i in (0,1)]
shared=[sorted(set.intersection(*parts)) for parts in by_endpoint]
assert shared==[[3],[4]] and p["death_total"]==3
repeat=[sorted((r[2][0],r[3][0]) for r in parts[i]) for i in (4,8,9)]
assert repeat[0]==repeat[1]==repeat[2]
assert tas[8][2][1:]==[12.5,24.5] and tas[18][2][1:]==[12.5,25.5] and tas[20][2][1:]==[12.5,25.5]

r=x["rms2005"]
allco=r["all_cohort"]
assert sum(st[1] for st in allco["strata"])==allco["n"]==1733
assert sum(r["first_trial"]["rnd"])==r["first_trial"]["n"]==484
assert sum(r["second_rnd_m_then_control"])==371
assert sum(r["events_2025"])==103
assert all(round(cnt/r["second_safety_assessed"]*100)==pct for _,cnt,pct in r["second_safety"])
assert r["beijing_2018_m_then_control"]["age_scope"] != r["asco_news_june_2018_m_then_control"]["age_scope"]
assert r["beijing_2018_m_then_control"]["dfs"] == r["editions_m_then_control"][1]["first"][:2]
assert r["beijing_2018_m_then_control"]["os"] == r["editions_m_then_control"][1]["os"][:2]

result={
 "xiangya": {"subgroup_percent_pairs":len(gaps)-2,"total_percent_pairs":2,
   "point_above_printed_upper":len(gaps),"minimum_gap_pp_allowing_rounding":float(min(gaps)),
   "total_gaps_pp_after_rounding":list(map(float,gaps[:2])),
   "compatible_chisquare_p":sum(v for _,v in t),"chisquare_p_total":len(t),
   "km_horizon_events_each_partition":[[sorted(s) for s in v] for v in by_endpoint],
   "common_km_event_count_os_efs":shared},
 "rms2005": {"observational_and_randomized_full_cohort":allco["n"],
   "high_risk_full_cohort":allco["strata"][2][1],
   "first_randomized":sum(r["first_trial"]["rnd"]),
   "second_screened":r["second_assessed"],"second_randomized":sum(r["second_rnd_m_then_control"]),
   "landmark_differences_percentage_points":[{"edition":e["edition"],"years":e["year"],"endpoint":e["key_endpoint"],
       "endpoint_diff":float(F(e["first"][0])-F(e["first"][1])),"os_diff":float(F(e["os"][0])-F(e["os"][1]))} for e in r["editions_m_then_control"]],
   "followup_clock_descriptive_gap_months":float(F(r["followup_2025_diagnosis_and_random_months"][0])-F(r["followup_2025_diagnosis_and_random_months"][1])),
   "safety_percentages":[[label,cnt,round(cnt/r["second_safety_assessed"]*100,6)] for label,cnt,_ in r["second_safety"]]},
 "status":"PASS"}
print(json.dumps(result,ensure_ascii=False,indent=2))
