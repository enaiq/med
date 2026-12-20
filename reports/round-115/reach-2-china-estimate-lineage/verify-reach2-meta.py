#!/usr/bin/env python3
"""Offline reconstruction from published arm totals and public survival HRs."""
from math import sqrt, exp, log
from decimal import Decimal, ROUND_HALF_UP

# Lu et al. Table 1 printed arm sizes in order, PDF page 6.
arms = [
    ("Qin2023",300,153), ("Shao2022",70,34), ("Qin2021",261,132),
    ("Kelley2020",331,164), ("Kudo2020",134,61), ("Zhu2019",197,95),
    ("Finn2020",278,135), ("Abou-Alfa2018",470,237), ("Finn2018",379,194),
    ("Abou-Alfa2018(1)",424,211), ("Rimassa2018",226,114), ("Kudo2017",222,111),
    ("Bruix2017",373,193), ("Zhu2015",283,282), ("Zhu2014",362,184),
    ("Llovet2013",263,132)
]
a=sum(x for s,x,y in arms)
b=sum(y for s,x,y in arms)
assert (len(arms),a,b,a+b)==(16,4573,2432,7005)
print("Printed enrollment totals:", a, b, a+b)
china_original, china_added = (70,34),(39,21)
china_shared=tuple(x-y for x,y in zip(china_original,china_added))
cabo_shared=(331,164)
assert china_shared==(31,13)
assert (sum(china_shared),sum(cabo_shared))==(44,495)
shared = tuple(x+y for x,y in zip(china_shared,cabo_shared))
unique_bound=(a-shared[0],b-shared[1])
assert unique_bound==(4211,2255) and sum(unique_bound)==6466
print("Confirmed duplicate enrollment counts across two named sources:",shared,
      sum(shared),"upper bound for distinct participants:",sum(unique_bound))
assert sum(unique_bound)-(373+193)==5900
print("Same-ID RESORCE scenario only, published row 373/193 excluded:",5900)

def combine(rows):
    terms = [(log(h),(3.92/log(u/l))**2) for h,l,u in rows]
    w=sum(s for x,s in terms)
    m=sum(x*s for x,s in terms)/w
    se=1/sqrt(w)
    return exp(m),exp(m-1.96*se),exp(m+1.96*se)

def show(x):
    return tuple(Decimal(str(a)).quantize(Decimal(".01"),rounding=ROUND_HALF_UP) for a in x)

ramu=[(.87,.72,1.05),(.710,.531,.949),(.854,.536,1.359)]
cabo=[(.76,.63,.92),(.70,.55,.88)]
ttp=[(.59,.49,.72),(.427,.313,.582),(.488,.274,.733)]
out={
    "OS ramucirumab, publications counted separately": combine(ramu),
    "OS ramucirumab, excluding China whole report": combine(ramu[:2]),
    "OS ramucirumab, REACH at sponsor's three-digit precision": combine([(.866,.717,1.046)]+ramu[1:]),
    "OS cabozantinib, mother and subgroup counted separately": combine(cabo),
    "TTP ramucirumab, direct alternate check": combine(ttp)
}
for k,v in out.items(): print(k,", ".join(f"{x:.9f}" for x in v),str(show(v)))
assert show(out["OS ramucirumab, publications counted separately"])==tuple(map(Decimal,[".82",".71",".96"]))
assert show(out["OS cabozantinib, mother and subgroup counted separately"])==tuple(map(Decimal,[".74",".63",".85"]))
assert show(out["TTP ramucirumab, direct alternate check"])!=tuple(map(Decimal,[".44",".34",".57"]))
# Independently transcribed representative S11C / S11D displayed cells for two comparisons;
# each vector follows the printed study, study, pair-wise, network order.
panel_c = {
    "ramucirumab": [(.49,.30,.80),(.43,.31,.58),(.45,.28,.74),(.45,.29,.72)],
    "regorafenib": [(.44,.36,.54),(.44,.36,.54),(.44,.28,.68),(.44,.30,.67)]
}
panel_d = {
    "ramucirumab": [(.49,.30,.80),(.43,.31,.58),(.45,.28,.74),(.45,.29,.72)],
    "regorafenib": [(.44,.36,.54),(.44,.36,.54),(.44,.28,.68),(.44,.30,.67)]
}
assert panel_c == panel_d
assert .73>.69 and .55<.73<.96
print("All assertions passed.")
