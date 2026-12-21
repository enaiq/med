#!/usr/bin/env python3
"""GOG 281 clinical aggregate checks; Python standard library, offline."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from statistics import NormalDist
from math import sqrt, log, exp, comb
from fractions import Fraction
import json

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a = e["audit_fields"]
cn, lba, org = (a[k] for k in ("china", "lba", "original"))
idn = a["identity"]
D = Decimal

def pct(x, n, places):
    return (100 * D(x) / D(n)).quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)

n0, n1 = org["randomized_arms"]
assert sum(org["randomized_arms"]) == lba["n"] == cn["n"] == 260
assert sum(org["pfs_events"]) == 217
assert [pct(x,n,0) for x,n in zip(org["pfs_events"],(n0,n1))] == [78,89]
assert cn["pfs_months"] == lba["median_pfs_months"] and cn["hr"] == lba["hr"][0]
assert lba["volume"] == cn["ref58"]["volume"] and cn["ref58"]["year"] - lba["year"] == 5
print(f"PFS events: {org['pfs_events']} / {[n0,n1]} -> 78%, 89%; total 217")
print(f"Actual cited conference record, {lba['year']} vol {lba['volume']}; domestic bibliographic year {cn['ref58']['year']}")

treatments = org["soc_candidate_labels"]
assert len(treatments["endocrine"]) == 2 and len(treatments["cytotoxic"]) == 3
assert a["identity"]["future_parenthetical"] == idn["other"]["code"]
assert idn["actual"]["nct"] != idn["other"]["nct"]
assert idn["actual"]["randomized_eligible"] == 260 and idn["other"]["randomized_eligible"] == 565
print("SOC classes: 2 endocrine and 3 chemotherapy choices; option counts do not represent patient shares")
print(f"Protocol identity: {idn['actual']['code']} {idn['actual']['nct']} vs {idn['other']['code']} {idn['other']['nct']}")

def candidate_count(rendered, denom):
    return [k for k in range(denom+1) if pct(k,denom,1)==D(rendered)]

found = [candidate_count(r,n) for r,n in zip(lba["orr_per_arm_percent_one_decimal"],(n0,n1))]
assert found == [[34],[8]]
x,y=found[0][0],found[1][0]
b,d=n0-x,n1-y
odds=x*d/(y*b)
se=sqrt(1/x+1/y+1/b+1/d)
z=NormalDist().inv_cdf(.975)
lo,hi=exp(log(odds)-z*se),exp(log(odds)+z*se)
p_obs=comb(n0,x)*comb(n1,y)
weights=[comb(n0,k)*comb(n1,x+y-k) for k in range(max(0,x+y-n1),min(n0,x+y)+1)]
fisher=Fraction(sum(w for w in weights if w<=p_obs),comb(n0+n1,x+y))
assert round(odds,1)==lba["orr_or_printed"][0] and [round(lo,2),round(hi,2)]==lba["orr_or_printed"][1:]
assert fisher < Fraction(1,10000)
print(f"Conditional ORR counts: {x}/{n0} vs {y}/{n1}; crude OR {odds:.9f}; log-Wald {lo:.9f} {hi:.9f}; Fisher {float(fisher):.10f}")
print("PASS")
