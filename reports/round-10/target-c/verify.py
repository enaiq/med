#!/usr/bin/env python3
"""Reproduce TARGET-C aggregate arithmetic using Python 3 only."""
from datetime import date
from fractions import Fraction
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist
from math import erfc, exp, log, lgamma, sqrt
import json
d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["trial"]
def pretty(x):
    return f"{x:.8f}"
def two_sided_z_p(z):
    return erfc(abs(z) / sqrt(2))
def fisher_prob_ordered(a,b,c,e):
    n1, n2, s = a+b, c+e, a+c
    def lchoose(n,k):
        return lgamma(n+1) - lgamma(k+1) - lgamma(n-k+1)
    lo, hi = max(0, s-n2), min(n1, s)
    weights = [exp(lchoose(n1,x) + lchoose(n2,s-x) - lchoose(n1+n2,s))
               for x in range(lo, hi+1)]
    return sum(w for w in weights if w <= weights[a-lo]*(1+1e-10))/sum(weights)
def pct(n,q):
    return float(Fraction(n*100,q))
zcrit = NormalDist().inv_cdf(.975)
n, v, p = d["analysis_n"], d["cgh_3round_acn_cases"], d["printed_3round_acn_pct"]
assert sum(d["initial_randomized"]) == 19582 and sum(n) == 19373
for ni,vi,pi in zip(n,v,p):
    poss=[i for i in range(ni+1) if (Decimal(i*100)/Decimal(ni)).quantize(Decimal("0.01"),rounding=ROUND_HALF_UP)==Decimal(str(pi))]
    assert poss==[vi]
for c in d["contrasts"]:
    i,j=c["groups"]
    a,b,c0,e=v[i],n[i]-v[i],v[j],n[j]-v[j]
    raw_or=a*e/(b*c0)
    s=sqrt(sum(1/x for x in (a,b,c0,e)))
    p0=(a+c0)/(n[i]+n[j])
    pearson=(a/n[i]-c0/n[j]) / sqrt(p0*(1-p0)*(1/n[i]+1/n[j]))
    vals=(raw_or, exp(log(raw_or)-zcrit*s), exp(log(raw_or)+zcrit*s),
          two_sided_z_p(log(raw_or)/s), two_sided_z_p(pearson), fisher_prob_ordered(a,b,c0,e))
    print("comparison", i,j, "OR, Wald CI, Wald/Pearson/exact P:", *(pretty(k) for k in vals))
p1, p0 = v[2]/n[2], v[0]/n[0]
rd=p1-p0
se=sqrt(p1*(1-p1)/n[2] + p0*(1-p0)/n[0])
L,U=rd-zcrit*se,rd+zcrit*se
assert L<d["noninferiority_fraction_protocol"]<U
assert L< -d["noninferiority_margin_magnitude_fraction_pumc"] <U
print("risk-adapted minus colonoscopy crude percentage points, Wald CI:",*(pretty(100*x) for x in (rd,L,U)))
b=d["baseline_fit"]
print("baseline FIT positive vs all / tested (PUMC / CGH)",*(pretty(pct(b["positive"],b[q])) for q in ("assigned_and_pumc_table_denominator","pumc_body_completed","cgh_body_completed")))
for i in d["subsequent_fit"]:
    print("later FIT positive vs tested",pretty(pct(i["positive"],i["completed"])))
assert 1000*d["Hb_g_feces"]["cgh_threshold_mg"]/d["Hb_g_feces"]["mmr_threshold_ug"]==1000
r=d["randomness_software"]
assert date.fromisoformat(r["cran_4_0_3"]) > date.fromisoformat(r["reference_aug2018_cut_check_date"])
print("Four-round case increments:", [j-i for i,j in zip(v,d["mmr_4round_acn_cases"])])
