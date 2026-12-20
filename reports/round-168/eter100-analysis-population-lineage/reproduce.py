#!/usr/bin/env python3
"""Only published aggregate counts and display checks; standard-library, offline."""
from functools import lru_cache
import json
from math import exp, fsum, isclose, lgamma, log, log1p, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

if sys.argv[1:] == ["--stdin"]:
    d = json.load(sys.stdin)
elif not sys.argv[1:]:
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
else:
    raise SystemExit("Usage: python3 reproduce.py [--stdin]")


def one_decimal_match(value, displayed):
    return abs(value - displayed) < .05 - 1e-9


def compatible_rate(pct, denom):
    return [k for k in range(denom+1) if one_decimal_match(100*k/denom, pct)]


@lru_cache(None)
def log_comb(n, k):
    return lgamma(n+1) - lgamma(k+1) - lgamma(n-k+1)


def binomial_tail(n, p, lo, hi):
    return fsum(exp(log_comb(n, k) + k*log(p) + (n-k)*log1p(-p))
                for k in range(lo, hi+1))


def exact_cp(k, n):
    ans = []
    for lower in (True, False):
        if (lower and k == 0) or (not lower and k == n):
            ans.append(float(not lower))
            continue
        a, b = 0.0, 1.0
        for _ in range(42):
            p = (a+b)/2
            tail = binomial_tail(n, p, k, n) if lower else binomial_tail(n, p, 0, k)
            if (lower and tail < .025) or (not lower and tail > .025):
                a = p
            else:
                b = p
        ans.append((a+b)/2)
    return ans


def compatible_cp(rate, cap):
    point, lo, hi = rate
    out = []
    for n in range(1, cap+1):
        for k in compatible_rate(point, n):
            l, u = exact_cp(k, n)
            if one_decimal_match(100*l, lo) and one_decimal_match(100*u, hi):
                out.append((k, n, l, u))
    return out


def dl_OR(tab):
    theta, w = [], []
    for ((a, n), (c, m)) in tab:
        b, e = n-a, m-c
        assert min(a, b, c, e) > 0
        theta.append(log(a*e/(b*c)))
        w.append(1/(1/a+1/b+1/c+1/e))
    s = fsum(w)
    mu = fsum(y*v for y, v in zip(theta,w))/s
    q = fsum(v*(y-mu)**2 for y,v in zip(theta,w))
    df = len(theta)-1
    tau = max(0, (q-df)/(s-fsum(v*v for v in w)/s))
    wr = [1/(1/v+tau) for v in w]
    sr = fsum(wr)
    pr = fsum(y*v for y,v in zip(theta,wr))/sr
    h = NormalDist().inv_cdf(.975)/sqrt(sr)
    return (exp(pr), exp(pr-h), exp(pr+h), q, tau, max(0,(q-df)/q) if q else 0)


t, x = d["trial"], d["transfer"]
assert [sum(t[k]) for k in ["randomised","safety_treated","full_analysis"]] == [531,528,527]
assert t["randomised"] == x["esmo_2024"]["n"] and sum(x["pan_2026"]["n"]) == 531
assert [v-w for v,w in zip(x["pan_2026"]["n"], t["randomised"])] == [-2,2]
assert x["asco_2025"]["n"] == t["full_analysis"][::-1]
assert x["asco_2025"]["cutoff"] == t["cutoff"]
assert x["asco_2025"]["median_followup_months"] == t["median_followup_months"]
assert x["bjcancer"]["FAS_n"] == t["full_analysis"]
pf = t["pfs"]["comparisons"]
a,b = [(v["median"][0]-v["median"][1]) for v in (pf["FAS"],pf["PPS"])]
assert isclose(a, 9.2) and isclose(b, 8.0)
print("Fixed arm order as reported:",t["arm_order"])
print("Randomized / treated / FAS:",t["randomised"],t["safety_treated"],t["full_analysis"])
print("ESMO 2024 randomization / Pan review's allocated counts:",x["esmo_2024"]["n"],x["pan_2026"]["n"])
print("ASCO 2025 efficacy row:",x["asco_2025"]["n"])
print(f"Simple median-PFS gap, FAS and PPS: {a:.1f} and {b:.1f} months")

mr = x["asco_2025"]["ORR_pct"]
a1 = [compatible_rate(v,n) for v,n in zip(mr,x["asco_2025"]["n"])]
a2 = [compatible_rate(v,n) for v,n in zip(mr,t["full_analysis"])]
assert a1 == [[189],[66]] and a2 == [[],[]]
print(f"ASCO overall ORR one-decimal integer-compatible counts: {a1} on its n; {a2} on Lancet FAS n")
for item in x["asco_2025"]["cp_subgroups"]:
    pair = [compatible_cp(rate,max_n) for rate,max_n in zip(item["rates"],t["randomised"])]
    assert [[x[:2] for x in col] for col in pair] == [[tuple(z)] for z in item["implied_k_n"]]
    assert sum(col[0][1] for col in pair) == item["total"]
    show = [f"{k}/{n} [{100*lo:.6f}, {100*hi:.6f}]" for (k,n,lo,hi), in pair]
    print(item["name"]," | ".join(show))

m=d["meta"]
tb=m["table1_orr_k_n"]
assert sum(z[1] for sides in tb for z in sides)==m["published_ORR_aggregate"]["n"]
cr=m["table1_eter_CR"]["cell_as_printed"]
assert not one_decimal_match(100*cr[0]/cr[1], cr[2])
control=m["table1_typographical_ORR_pairs"]
assert control["checkmate9ER"] == control["keynote426"]
assert all(one_decimal_match(100*k/n,v) for (k,n),v in zip(tb[0],control["checkmate9ER"]))
assert all(not one_decimal_match(100*k/n,v) for (k,n),v in zip(tb[4],control["keynote426"]))
res=dl_OR(tb)
om=dl_OR(tb[:2]+tb[3:])
ed=tb[:2]+[[[tb[2][j][0],t["full_analysis"][j]] for j in range(2)]]+tb[3:]
alt=dl_OR(ed)
assert [round(v,2) for v in res[:3]] == [m["published_ORR_aggregate"]["OR"]]+m["published_ORR_aggregate"]["CI95"]
assert round(100*res[5]) == m["published_ORR_aggregate"]["I2_pct"]
print("ETER100 CR in meta-analysis:",f"{cr[0]}/{cr[1]}={100*cr[0]/cr[1]:.6f}%, shown {cr[2]:.1f}%")
print("Two adjacent-study percentage pairs:",control)
print("KEYNOTE-426 count-derived percentages:",[round(100*k/n,6) for k,n in tb[4]])
for name,(p,l,u,q,tau,i) in (("published counts",res),("denominator-only sensitivity",alt),("omit ETER100",om)):
    print(f"ORR {name}: {p:.9f} [{l:.9f}, {u:.9f}], Q={q:.9f}, tau2={tau:.9f}, I2={i*100:.6f}%")
