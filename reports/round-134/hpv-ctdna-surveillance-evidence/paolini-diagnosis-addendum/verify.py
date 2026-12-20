#!/usr/bin/env python3
"""Offline reproduction of Paolini et al., figs. 1–2, using aggregate study rows."""
import json
import math
from pathlib import Path
from statistics import NormalDist

src = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
z = NormalDist().inv_cdf(.975)


def row_stats(row):
    _, a, b, c, d, *_ = row
    if not all([a,b,c,d]):
        a,b,c,d=[v+src["correction"] for v in (a,b,c,d)]
    lm = math.log((b/(a+b))/(c/(c+d)))
    return lm,(1/a-1/(a+b)+1/d-1/(c+d)),(1/b-1/(a+b)+1/c-1/(c+d))


def triple(m,v):
    delta=z*math.sqrt(v)
    return [math.exp(m),math.exp(m-delta),math.exp(m+delta)]


def matches(values, labels):
    return [f"{v:.3f}" for v in values] == labels


def pool(rows, variance):
    ev=[row_stats(r) for r in rows]
    y=[x[0] for x in ev]
    v=[x[variance] for x in ev]

    def wmean(tau):
        w=[1/(a+tau) for a in v]
        return math.fsum(a*b for a,b in zip(y,w))/math.fsum(w),w

    def profile(tau):
        center,w=wmean(tau)
        return math.fsum(math.log(a+tau) for a in v)+math.log(math.fsum(w))+math.fsum(b*(a-center)**2 for a,b in zip(y,w))

    lo,hi=0.0,100.0
    for _ in range(150):
        l=(2*lo+hi)/3
        r=(lo+2*hi)/3
        if profile(l)<profile(r):
            hi=r
        else:
            lo=l
    tau=(lo+hi)/2
    if profile(0)<=profile(tau):
        tau=0.
    center,w=wmean(tau)
    vals=triple(center,1/math.fsum(w))
    return {"tau_squared":round(tau,7),"point_ci95":[round(x,8) for x in vals]}


def main():
    r=src["rows"]
    has_controls=[x for x in r if x[3]+x[4]>0]
    findings=[]
    for x in r:
        lm,vp,vm=row_stats(x)
        cp,cm=triple(lm,vp),triple(lm,vm)
        findings.append({"study":x[0],
                         "fig2_print":x[5:],
                         "raw_reference_negative_count":x[3]+x[4],
                         "using_positive_log_variance":[round(a,8) for a in cp],
                         "ordinary_negative_log_variance":[round(a,8) for a in cm],
                         "using_positive_variance_matches_print":matches(cp,x[5:]),
                         "ordinary_negative_variance_matches_print":matches(cm,x[5:])})
    a=pool(r,1)
    out={"n_rows":len(r),"fig1_reference_positive_sum":sum(x[1]+x[2] for x in r),
         "fig1_reference_negative_sum":sum(x[3]+x[4] for x in r),
         "rows_lacking_any_reference_negative":len(r)-len(has_controls),
         "print_matches_using_positive_log_variance":sum(x["using_positive_variance_matches_print"] for x in findings),
         "print_matches_using_ordinary_negative_log_variance":sum(x["ordinary_negative_variance_matches_print"] for x in findings),
         "pooled_fig2_cross_variance_matches":matches(a["point_ci95"],src["pooled_nlr_published"]),
         "pool_REML_fig2_source_formula":a,
         "pool_REML_conventional_preserving_all_13":pool(r,2),
         "pool_REML_conventional_reference_negatives_present_only":pool(has_controls,2),
         "row_reproduction":findings}
    assert len(r)==13
    assert out["print_matches_using_positive_log_variance"]==13
    assert out["print_matches_using_ordinary_negative_log_variance"]==1
    assert out["pooled_fig2_cross_variance_matches"]
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))

if __name__=="__main__":
    main()
