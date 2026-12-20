#!/usr/bin/env python3
"""Recompute publication-level aggregates; no network or participant data."""
from fractions import Fraction as F
from math import sqrt
from decimal import Decimal as D
def grid(n, value):
    value=F(value)
    return [i for i in range(30*n+1) if abs(F(i,n)-value)<=F(1,200)]
means=["22.42","22.63","23.59","24.65","21.84","22.08","23.14","24.53"]
assert not grid(49, means[0]) and all(grid(49,m) for m in means[1:])
assert grid(48, means[0])==[1076]
lo=(D("22.42")-D(".005"))*49
hi=(D("22.42")+D(".005"))*49
def pooled_sd(x,y,gap):
    return sqrt((48*(x*x+y*y)+24.5*gap*gap)/97)
slo,shi=pooled_sd(3.975,3.835,.13),pooled_sd(3.985,3.845,.15)
assert D("65.505") < D("65.515") and shi<3.925
print("n=49 integer sum interval:",lo,hi)
print("mean compatibility counts:",[len(grid(49,m)) for m in means])
print("pooled age center / SD / SD interval:",65.50,*(f"{v:.6f}" for v in (pooled_sd(3.98,3.84,.14),slo,shi)))
