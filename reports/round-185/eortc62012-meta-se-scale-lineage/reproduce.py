#!/usr/bin/env python3
"""Replicate printed study aggregate arithmetic, not the study software."""
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
from json import loads
from math import exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

d = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
p = d["published"]
src = d["comparison"]["source_intervals"]
normal = NormalDist()
Z95 = normal.inv_cdf(.975)
def D(x):
    return Decimal(str(x))
def round2(a):
    return D(a).quantize(Decimal(".01"),rounding=ROUND_HALF_UP)
def stats(hr,se,tau=0):
    x = [log(a) for a in hr]
    w = [1/(s*s+tau) for s in se]
    sw = sum(w)
    m = sum(a*b for a,b in zip(x,w))/sw
    z = m*sqrt(sw)
    q = sum(wi*(xi-m)**2 for wi,xi in zip(w,x))
    c = sw - sum(wi*wi for wi in w)/sw
    tau_dl = max(0,(q-len(hr)+1)/c)
    return {"estimate":[exp(m),exp(m-Z95/sqrt(sw)),exp(m+Z95/sqrt(sw))],
            "weight":[100*wi/sw for wi in w],"p":2*normal.cdf(-abs(z)),"tau":tau_dl,"q":q}
def se_from_ci(q):
    lo,hi = q["interval"]
    return log(hi/lo)/(2*normal.inv_cdf((1+q["level"])/2))
def f(a):
    return " ".join("%.6f" % v for v in a)

assert sum(sum(a) for a in p["randomized_selected_arms"]) == 1108
for k in ["os","pfs"]:
    z = p[k]
    for s,q in zip(z["se_te"],src[k]):
        if q is not None:
            a,b=q["interval"]
            assert D(b)-D(a)==D(s)
    init=stats(z["hr"],z["se_te"])
    assert [round2(x) for x in init["estimate"]]==[D(x) for x in z["pooled"]]
    assert [round(x,1) for x in init["weight"]]==z["weight_pct"]
    assert round2(init["p"])==D(z["p"]) and init["tau"]==z["tau_sq"]
    altered=[s if q is None else se_from_ci(q) for s,q in zip(z["se_te"],src[k])]
    mod=stats(z["hr"],altered)
    dl=stats(z["hr"],altered,mod["tau"])
    print("%s printed inputs: %s; weights %s; P %.6f" % (k.upper(),f(init["estimate"]),f(init["weight"]),init["p"]))
    print("%s SE variant: %s; fixed %s, P %.6f; DL random %s" %
            (k.upper(),f(altered),f(mod["estimate"]),mod["p"],f(dl["estimate"])))
    if k=="pfs":
        assert mod["estimate"][2]<1<dl["estimate"][2]
        # Conservative rounding bound under the same fixed model.
        # A ratio of weighted sums is monotone in each weight with others fixed.
        wi = []
        for s,q in zip(z["se_te"],src[k]):
            if q is None:
                wi.append([1/(s+.00005)**2,1/(s-.00005)**2])
            else:
                l,h = q["interval"]; zp=normal.inv_cdf((1+q["level"])/2)
                wi.append([(2*zp/log((h+.005)/(l-.005)))**2,
                           (2*zp/log((h-.005)/(l+.005)))**2])
        xx = [log(t+.005) for t in z["hr"]]
        worst_m = max(sum(a*b for a,b in zip(xx,w))/sum(w) for w in product(*wi))
        upper=exp(worst_m+Z95/sqrt(sum(w[0] for w in wi)))
        assert .991 < upper < .992
        print("PFS fixed sensitivity, conservative upper under displayed rounding: %.6f" % upper)

orr = p["orr"]["rows"]
rrs = [(a/n)/(b/m) for a,n,b,m in orr]
odds = [(a/(n-a))/(b/(m-b)) for a,n,b,m in orr]
assert [round2(x) for x in rrs]==[D(x) for x in p["orr"]["row_rr"]]
mh_rr=sum(a*m/(n+m) for a,n,b,m in orr)/sum(b*n/(n+m) for a,n,b,m in orr)
mh_or=sum(a*(m-b)/(n+m) for a,n,b,m in orr)/sum(b*(n-a)/(n+m) for a,n,b,m in orr)
assert round2(mh_rr)==D(p["orr"]["common"][0]) and round2(mh_or)!=D(p["orr"]["common"][0])
assert p["orr"]["fig_caption"]!=p["orr"]["body_label"]
print("Judson ORR: RR %.6f versus OR %.6f; common MH: RR %.6f versus OR %.6f" % (rrs[2],odds[2],mh_rr,mh_or))
