#!/usr/bin/env python3
"""Exact rational feasibility of published group-level Kaplan–Meier rates."""
import json
from fractions import Fraction as F
from math import floor
from pathlib import Path

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))["main"]

def shown(p):
    return floor(1000*p + F(1,2))

def sequences(n):
    # Positive paths; a death with risk size one reaches zero permanently.
    def walk(r, p, stamps):
        yield p, stamps
        for k in range(r, 1, -1):
            q=p*F(k-1,k)
            yield from walk(k-1,q,stamps+(shown(q),))
    return walk(n,F(1),(1000,))

def reaches(stamps, target):
    j=0
    for s in stamps:
        while j<len(target) and target[j]==s:
            j+=1
        if j==len(target):
            return True
    return False

def screen(n, target):
    counts=[0]*len(target)
    all_matches=pairs23=paths=0
    attainable=set()
    for p,s in sequences(n):
        paths+=1
        attainable.add(p)
        for j,w in enumerate(target):
            counts[j]+=s[-1]==w
        all_matches+=reaches(s,target)
        pairs23+=reaches(s,target[-2:])
    return {"positive_paths":paths,"pointwise_matching_prefixes":counts,
            "paths_compatible_with_full_sequence":all_matches,
            "paths_compatible_with_last_two_times":pairs23}, attainable

def band(v):
    return (F(2*v-1,2000), F(2*v+1,2000))

main, _=screen(d["n"],d["os_tenths_of_percent"])
b3,b5=map(band,d["os_tenths_of_percent"][-2:])
ratio=(b5[0]/b3[1], b5[1]/b3[0])
risk_cap=floor(d["n"]*b3[1])
compatible_death_products=sorted({p for p,_ in sequences(risk_cap) if ratio[0]<=p<=ratio[1]})
s6=d["subgroup_rows"][1]
six, possible=screen(s6["n"],s6["tenths_of_percent"])
unique_rates=sorted(set(s6["tenths_of_percent"]),reverse=True)
neighbors={}
for val in unique_rates:
    exact=F(val,1000)
    bounds=(max(p for p in possible if p<exact),min(p for p in possible if p>exact))
    neighbors[str(val)]={"below_percent":round(100*float(bounds[0]),9),"above_percent":round(100*float(bounds[1]),9)}
swapped={}
for own,opp in [(0,1),(1,0)]:
    x,_=screen(d["subgroup_rows"][own]["n"],d["subgroup_rows"][opp]["tenths_of_percent"])
    swapped[str(d["subgroup_rows"][own]["n"])]=x["paths_compatible_with_full_sequence"]>0
out={"main":main,
     "three_to_five_year_bound":{"survival_ratio_bounds":[round(float(p),9) for p in ratio],
       "risk_set_upper_bound_after_year3":risk_cap,
       "compatible_positive_products":list(map(str,compatible_death_products)),
       "survival_if_three_remain_without_censor":str(F(3,d["n"])),
       "minimum_survival_if_three_remain_with_censor":str(F(3,d["n"]-1)),
       "printed_three_year_rate_band":[str(p) for p in b3]},
     "subgroup_n6":six,"subgroup_n6_neighbouring_attainable_rates":neighbors,
     "opposite_nominal_denominator_feasibility_only":swapped,
     "stage_count_positive_control":sum(d["stage_counts"])}
print(json.dumps(out,ensure_ascii=False,indent=2))
