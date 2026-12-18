"""Reproduce published aggregate checks using only Python's standard library.
Run: python recompute.py (expects counts.csv alongside the script).
No patient-level records or external packages are needed.
"""
import csv
import math
from collections import defaultdict
from pathlib import Path

rows = defaultdict(list)
with Path(__file__).with_name("counts.csv").open(encoding="utf-8") as f:
    for r in csv.DictReader(f):
        rows[r["endpoint"]].append((int(r["events"]), int(r["total"])))

def test_risk(groups):
    cases = sum(x for x,n in groups)
    n = sum(n for x,n in groups)
    p = cases / n
    chi = sum((x-m*p)**2 / (m*p*(1-p)) for x,m in groups)
    df = len(groups)-1
    q = chi/2
    # Exact survival functions for chi-square df 1, 2 and 3.
    if df == 1:
        tail = math.erfc(math.sqrt(q))
    elif df == 2:
        tail = math.exp(-q)
    elif df == 3:
        tail = math.erfc(math.sqrt(q)) + 2*math.sqrt(q/math.pi)*math.exp(-q)
    else:
        raise ValueError(df)
    return chi, tail

def sumgroups(groups):
    return tuple(map(sum,zip(*groups)))

def fisher2(group1,group2):
    a,n1 = group1
    b,n2 = group2
    k = a+b
    lo,hi = max(0,k-n2),min(n1,k)
    weight = lambda i: math.comb(n1,i)*math.comb(n2,k-i)
    observed = weight(a)
    return sum(w for w in map(weight, range(lo,hi+1)) if w<=observed)/math.comb(n1+n2,k)

def poisson_wald(group1,group2):
    a,n = group1
    b,m = group2
    z = math.log((a/n)/(b/m))/math.sqrt(1/a+1/b)
    return math.erfc(abs(z)/math.sqrt(2))

risk = rows["risk"]
high2, low2 = sumgroups(risk[2:]), sumgroups(risk[:2])
high1, low1 = sumgroups(risk[1:]), risk[0]
assert sumgroups(risk)==(94,31720)
for title,groups in [("four_groups",risk),("three_groups",[*risk[:2],high2]),("at_least_one_vs_none",[high1,low1]),("at_least_two_vs_lower",[high2,low2])]:
    print(title, groups, "Pearson chi2, p", test_risk(groups))
print("at_least_two_vs_lower Fisher two-sided", fisher2(high2,low2))
a,n = high2
b,m = low2
rr=(a/n)/(b/m)
se=math.sqrt(1/a-1/n+1/b-1/m)
print("RR and log-Wald 95% CI", rr, math.exp(math.log(rr)-1.95996398454*se), math.exp(math.log(rr)+1.95996398454*se))
for domain in ("density","age"):
    base,*others=rows[domain]
    for j,group in enumerate(others,1):
        print(domain,j,"vs first: Pearson P, Fisher P, Poisson log-RR Wald P",test_risk([base,group])[1],fisher2(base,group),poisson_wald(base,group))
(a,n),(b,m)=rows["density_lt25_sensitivity"]
print("BUS minus MAM sensitivity, percentage points:", 100*(a/n-b/m))
assert round(test_risk([high2,low2])[1],6)==0.083744
assert round(fisher2(high2,low2),6)==0.088177
assert round(test_risk([high1,low1])[1],6)==0.000982
assert abs(100*(a/n-b/m)+40)<1e-9
