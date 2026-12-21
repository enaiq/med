#!/usr/bin/env python3
"""Offline JCOG1008 checks of published aggregate fields; standard library."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
from math import comb, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist
import json

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
d = e["data"]
a = d["early"]
b = d["later"]
n0,n1 = d["randomized_n"]
assert n0+n1==261
truth = [(m,h,int(m and (h or not h)),int(m or h)) for m,h in product((0,1),repeat=2)]
assert [(m,h) for m,h,cn,jco in truth if cn!=jco]==[(0,1)]
print(f"M/E truth table: {truth}")

norm = NormalDist()
control = d["criterion_design"]["control_assumed_5y_survival"]
margin = d["criterion_design"]["margin"]
translated = control**margin
assert abs((control-translated)-.1)<.00001
print(f"Design interpretation of 5y value: {control}**{margin}={translated:.9f}; absolute difference={control-translated:.9f}")

alpha = a["one_sided_alpha"]
crit = norm.inv_cdf(1-alpha)
point,low,high=a["reported_hr"]
assert round(100*(1-2*alpha),1)==a["reported_ci_percent"]
assert high<margin and a["one_sided_p"]<alpha
def approximate(lo,hi):
    mu=(log(lo)+log(hi))/2
    se=(log(hi)-log(lo))/(2*crit)
    p_ni=norm.cdf((mu-log(margin))/se)
    return exp(mu),se,p_ni,2*norm.cdf(mu/se)
hr,se,p_ni,p_1 = approximate(low,high)
assert round(hr,2)==point
# With hi < margin on the whole box the z score decreases in lo and
# increases in hi. Hence upper/lower endpoints attain their extrema at corners.
assert high+.0005<margin
box=[approximate(l,h)[2] for l,h in product((low-.0005,low+.0005),(high-.0005,high+.0005))]
assert min(box)<=a["one_sided_p"]<=max(box)
print(f"HR={hr:.9f}, log-SE={se:.9f}, near NI P={p_ni:.9f}; interval={min(box):.9f}..{max(box):.9f}; superiority-vs-1 P={p_1:.9f} [Wald illustration]")
assert a["os_3y_pct"]!=b["os_5y_pct"] and b["hr95"][2]<margin
print(f"3-year OS {a['os_3y_pct']}; later 5-year OS {b['os_5y_pct']}")
print(f"Third interim info: {a['observed_deaths']}/{a['target_deaths']}")

def possible(s,n):
    return [k for k in range(n+1) if (100*Decimal(k)/Decimal(n)).quantize(Decimal("0.1"),rounding=ROUND_HALF_UP)==Decimal(s)]
counts = [possible(v,n) for v,n in zip(a["pct_completion"],(n0,n1))]
assert counts==[[123],[112]]
k0,k1=counts[0][0],counts[1][0]
p0,p1=k0/n0,k1/n1
rd=p1-p0
se_rd=sqrt(p0*(1-p0)/n0+p1*(1-p1)/n1)
z=norm.inv_cdf(.975)
obs=comb(n0,k0)*comb(n1,k1)
m=k0+k1
ways=[comb(n0,i)*comb(n1,m-i) for i in range(max(0,m-n1),min(m,n0)+1)]
fisher=Fraction(sum(p for p in ways if p<=obs),comb(n0+n1,m))
assert rd<0 and fisher>Fraction(".05")
print(f"Conditional completion: {k0}/{n0}, {k1}/{n1}; B-A {rd*100:.6f}pp; Wald [{(rd-z*se_rd)*100:.6f}, {(rd+z*se_rd)*100:.6f}]pp; Fisher {float(fisher):.10f}")
print("PASS")
