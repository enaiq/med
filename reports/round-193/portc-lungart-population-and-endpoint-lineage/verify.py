#!/usr/bin/env python3
"""Crosscheck published PORT-C endpoint roles and rounded aggregates."""
from fractions import Fraction as F
from itertools import product
from json import dumps, loads
from math import sqrt
from pathlib import Path

d=loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
p=d["port_c"]
n=p["mitt_arm_n"]

def proportion(k,n):
    return round(float(F(100*k,n)),9)

def fits(k,q,n):
    return (2*q-1)*n <= 2000*k < (2*q+1)*n

def denominator_grid(k,q,top):
    return [n for n in range(k,top+1) if fits(k,q,n)]

def block(rows):
    raw=[row["cells"] for row in rows]
    assert all(sum(x[0] for x in row["cells"])==row["total"] for row in rows)
    solutions=[]
    for sw in product((False,True),repeat=len(rows)):
        re=[row[::-1] if f else row for f,row in zip(sw,raw)]
        col_sums=[sum(row[j][0] for row in re) for j in range(2)]
        if col_sums==n and all(fits(k,q,n[j]) for row in re for j,(k,q) in enumerate(row)):
            solutions.append({"swap_ranks_1based":[i+1 for i,s in enumerate(sw) if s],
                              "counts":[[x[0] for x in row] for row in re],
                              "calculated_percent":[[proportion(x[0],n[j]) for j,x in enumerate(row)] for row in re]})
    return {"printed_column_sums":[sum(row[j][0] for row in raw) for j in range(2)],
            "solutions":solutions}

blocks={k:block(v) for k,v in p["table1"].items()}
assert [v["swap_ranks_1based"] for v in blocks["Pathology"]["solutions"]]==[[1,2]]
assert [v["swap_ranks_1based"] for v in blocks["PLNs"]["solutions"]]==[[1]]
assert [v["swap_ranks_1based"] for v in blocks["Tumor size"]["solutions"]]==[[]]

def log_wald(t):
    h,lo,hi,_=map(lambda x:F(str(x)),t)
    delta=F(1,200)
    lower,upper=(lo-delta)*(hi-delta),(lo+delta)*(hi+delta)
    return {"possible_midpoints":[round(sqrt(lower),9),round(sqrt(upper),9)],
            "printed_hr_window":[float(h-delta),float(h+delta)],
            "overlap":(h+delta)**2>lower and (h-delta)**2<upper}

wald={"early_mitt_dfs":log_wald(p["early_dfs"]["mITT"]),
      "late_mitt_dfs":log_wald(p["late"]["dfs_mitt"]),
      "late_pp_dfs":log_wald(p["late"]["dfs_pp"]),
      "late_mitt_os":log_wald(p["late"]["os_mitt"])}
assert [v["overlap"] for v in wald.values()]==[True,False,True,True]
changed=p["changed_assignment"]
assert [a+b for a,b in zip(p["pp_arm_n"],changed)]==n
assert p["china_guide_p_for_dfs"]==p["early_dfs"]["PP"][-1]

result={
   "table1":blocks,
   "adherence":{"per_arm_crossovers":changed,"paired_percent":[proportion(k,N) for k,N in zip(changed,n)],
                "combined_crossovers":sum(changed),"combined_percent":proportion(sum(changed),sum(n)),
                "denominators_up_to_randomized_matching_printed_21_7_with_k_44":denominator_grid(44,217,p["randomized_total"])},
   "populations":{"randomized_total":p["randomized_total"],"sum_mitt_arms":sum(n),"sum_pp_arms":sum(p["pp_arm_n"]),
                  "randomized_minus_mitt":p["randomized_total"]-sum(n),"lung_art_total":sum(d["lung_art"]["randomized"])},
   "conditional_log_wald":wald,
   "dfs_p_values":{k:row[-1] for k,row in p["early_dfs"].items()}
}
print(dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
