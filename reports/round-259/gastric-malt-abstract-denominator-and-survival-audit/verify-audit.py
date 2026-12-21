#!/usr/bin/env python3
"""Reproduce three public aggregate publication checks; no patient data."""
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction
from math import comb
from pathlib import Path
import json

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
n,m=d["cohort"]["gastric"],d["cohort"]["extragastric"]
assert n+m==d["cohort"]["total"]

def pct(k, n):
    return D(k)*100/D(n)
def fmt(v, digits=1):
    return str(v.quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP))
def fisher(a, b, c, e):
    row, other, pos, total=a+b,c+e,a+c,a+b+c+e
    def w(k):
        return comb(row,k)*comb(other,pos-k)
    xs=range(max(0,pos-other),min(row,pos)+1)
    obs=w(a)
    return Fraction(sum(w(k) for k in xs if w(k)<=obs),comb(total,pos))

a,b=d["hp"]["gastric_y_n"];c,e=d["hp"]["extragastric_y_n"]
assert a+b==n and c+e==m
p=fisher(a,b,c,e)
pr=D(p.numerator)/D(p.denominator)
assert fmt(pr,3)==d["hp"]["reported_table_p"]
out={"hp":{"gastric_pos_pct":fmt(pct(a,n)),"extragastric_pos_pct":fmt(pct(c,m)),
           "difference_extra_minus_gastric_pp":fmt(pct(c,m)-pct(a,n),8),"fisher_two_sided":fmt(pr,12),
           "fisher_two_sided_3dp":fmt(pr,3)}}
b=d["binary_record"]
G,E=[fmt(pct(k,n)) for k in b["gastric_y_n"]],[fmt(pct(k,m)) for k in b["extragastric_y_n"]]
assert sum(b["gastric_y_n"])==n and sum(b["extragastric_y_n"])==m
assert G[0]==b["gastric_yes_no_reported_pct"][0] and G[1]!=b["gastric_yes_no_reported_pct"][1]
assert E==b["extragastric_yes_no_reported_pct"]
out["binary_record"]={"gastric_in_print":b["gastric_yes_no_reported_pct"],"gastric_recomputed":G,"extragastric_recomputed":E}
i=d["ipi"]
assert tuple(map(sum,zip(i["low_counts_gastric_extra"],i["high_counts_gastric_extra"])))==(n,m)
out["survival"]=[]
for g in i["groups"]:
    for endpoint in ("PFS","OS"):
        s3,s5=map(D,g[endpoint])
        r={"risk":g["risk"],"endpoint":endpoint,"p3":str(s3),"p5":str(s5),"printed_change_pp":fmt(s5-s3)}
        if s5>s3:
            r["lower_bound_increase_1dp_symmetric_envelope_pp"]=fmt(max(D(0),(s5-D(".05"))-(s3+D(".05"))),2)
        out["survival"].append(r)
assert [r["printed_change_pp"] for r in out["survival"]]==["-8.5","-11.6","65.7","12.5"]
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
