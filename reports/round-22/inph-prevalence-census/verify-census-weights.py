#!/usr/bin/env python3
"""Apply Fang's published sample rates to the 2020 Shanghai census, not a national estimate."""
from fractions import Fraction
import json
from pathlib import Path

# Municipal statistics bureau, 2020 census table 3-1, persons; 90+ combines its three rows.
weights = [(60,876308,890142),(65,810242,837318),(70,504706,509268),
           (75,265538,286039),(80,167022,210751),(85,120809,187521),
           (90,41416+8047+888,77601+19488+2358)]
total = sum(m+f for _,m,f in weights)
assert total == 5815462
assert sum(m+f for a,m,f in weights if a>=80)==835901
source=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf8"))
for key in ("table4_sample_cumulative","supplement_S4_sample_cumulative"):
    raw={row["age_min"]:row for row in source[key]}
    for starts in ([60,65,70,75,80,85,90],[60,70,80,90]):
        result={}
        for ep in ("DESH","Radscale"):
            n=0
            for lo,hi in zip(starts, starts[1:]+[200]):
                for j,sex in enumerate(("male","female"),1):
                    l=raw[lo][sex]
                    h=raw.get(hi,{}).get(sex,{"n":0,ep:{"k":0}})
                    n+=sum(r[j] for r in weights if lo<=r[0]<hi)*Fraction(l[ep]["k"]-h[ep]["k"],l["n"]-h["n"])
            result[ep]=[round(float(n)),round(float(n/total*100),4)]
        print(key,starts,result)
