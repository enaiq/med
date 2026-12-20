#!/usr/bin/env python3
"""Reproduce published aggregate checks; Python standard library only."""
import json
import math
from pathlib import Path
from statistics import NormalDist
import sys

Z = NormalDist().inv_cdf(0.975)


def mh(rows):
    """Mantel–Haenszel risk ratio and usual log-scale variance."""
    num = den = variance_numerator = 0.0
    for n1, n0, a, c in rows:
        N = n1 + n0
        num += a * n0 / N
        den += c * n1 / N
        variance_numerator += (n1*n0*(a+c) - N*a*c) / N**2
    estimate = num / den
    se = math.sqrt(variance_numerator / (num * den))
    b = math.log(estimate)
    return estimate, math.exp(b-Z*se), math.exp(b+Z*se), math.erfc(abs(b)/(math.sqrt(2)*se))


def iv_dl(rows):
    changes = [(math.log((a/n1)/(c/n0)), 1/a-1/n1+1/c-1/n0)
               for n1,n0,a,c in rows]
    w = [1/v for _,v in changes]
    b = sum(k*t[0] for k,t in zip(w,changes))/sum(w)
    Q = sum(k*(t[0]-b)**2 for k,t in zip(w,changes))
    C = sum(w)-sum(k*k for k in w)/sum(w)
    tau2 = max(0,(Q-(len(rows)-1))/C)
    wr = [1/(v+tau2) for _,v in changes]
    mr = sum(k*t[0] for k,t in zip(wr,changes))/sum(wr)
    se = (1/sum(wr))**0.5
    return math.exp(mr), math.exp(mr-Z*se), math.exp(mr+Z*se), math.erfc(abs(mr)/(math.sqrt(2)*se))


def exact_binomial_interval(k,n):
    def q_increasing(f, target):
        lo, hi = 0., 1.
        for _ in range(65):
            mid = (lo+hi)*0.5
            if f(mid) < target:
                lo = mid
            else:
                hi = mid
        return (lo+hi)*0.5
    def tail(p, x):
        return math.fsum(math.comb(n,j)*p**j*(1-p)**(n-j) for j in range(x,n+1))
    return q_increasing(lambda p: tail(p,k), .025), q_increasing(lambda p: tail(p,k+1), .975)


def get_pairs(key, d):
    return [r[key] for r in d["trials"]]


def column_sums(rows):
    return tuple(map(sum,zip(*rows)))


def crude(xs, ns):
    return [100*x/n for x,n in zip(xs,ns)]


def floats(xs):
    return "/".join(f"{x:.6f}" for x in xs)


def rounded(xs,n):
    return [round(x,n) for x in xs]


def main(d):
    random = get_pairs("randomised", d)
    treated = get_pairs("treated", d)
    assert column_sums(random) == (472,326)
    assert column_sums(treated) == (467,291)
    print("Safety: randomized",column_sums(random),"treated",column_sums(treated))
    safety = {}
    for row in d["safety"]:
        vals = row["source_n"]
        cases = column_sums(vals)
        assert list(cases) == row["printed_n"]
        rates_R = crude(cases, column_sums(random))
        rates_S = crude(cases, column_sums(treated))
        assert rounded(rates_R,2) == row["printed_pct"]
        assert all(round(x,2)!=round(y,2) for x,y in zip(rates_R,rates_S))
        cells_R = [(*ns,*c) for ns,c in zip(random, vals)]
        cells_S = [(*ns,*c) for ns,c in zip(treated, vals)]
        print(row["id"], "random rates", floats(rates_R), "treated rates", floats(rates_S))
        # Table 4 fixed-model reproductions using the ordinary MH formula.
        if row["id"] in ("grade3plus", "dose_interruption_event", "fatal"):
            original_rr = mh(cells_R)
            assert rounded(original_rr[:3],2) == row["printed_rr"]
            safety[row["id"]]=(original_rr,mh(cells_S))
        # Additional standard inverse-variance/DL matches, not source code claims.
        elif row["id"] in ("serious", "dose_reduction_event", "discontinuation_event"):
            original_rr = iv_dl(cells_R)
            assert rounded(original_rr[:3],2) == row["printed_rr"]
    for k,(r,s) in safety.items():
        print(k,"MH random RR/L/U/P",floats(r),"MH treated RR/L/U/P",floats(s))
    for k in ("any","grade3plus"):
        row = next(x for x in d["safety"] if x["id"]==k)
        cases = row["printed_n"]
        assert crude(cases,column_sums(random))[0] > crude(cases,column_sums(random))[1]
        assert crude(cases,column_sums(treated))[0] < crude(cases,column_sums(treated))[1]
    for interval in safety["grade3plus"]:
        assert interval[1] < 1 < interval[2]
    print("Confirmed 7/7 numerators and 14/14 displayed percentages using all randomized denominators")
    c = d["cns"]
    c0,c1,t = c["code"],c["kry"],c["table3"]
    assert list(column_sums([c0["n"],c1["baseline_n"]])) == t["n"]
    assert list(column_sums([c0["orr"],c1["baseline_orr"]])) == t["orr"]
    def comp(ns,ds):
        return [n-q for n,q in zip(ns,ds)]
    assert comp(t["n"],t["dcr"]) == t["pd"]
    assert comp(c0["n"],c0["dcr"]) == list(column_sums([c0["pd"],c0["not_done_or_evaluable"]]))
    cns_dcr_rest = comp(t["dcr"],c0["dcr"])
    cns_pd_complement_rows = [(*c0["n"],*comp(c0["n"],c0["dcr"])),
                                (*c1["baseline_n"],*comp(c1["baseline_n"],cns_dcr_rest))]
    assert rounded(mh(cns_pd_complement_rows)[:3],2)==t["pd_rr"]
    ceiling = t["pd"][0]-c0["not_done_or_evaluable"][0]
    assert ceiling == 15
    print("CNS-PD complement MH RR/L/U/P",floats(mh(cns_pd_complement_rows)), "same-estimand upper bound",ceiling)
    o = mh([(*c0["n"],*c0["orr"]),(*c1["baseline_n"],*c1["baseline_orr"])])
    assert rounded(o[:3],2)==t["orr_rr"]
    print("Mixed-definition CNS ORR MH RR/L/U/P",floats(o))
    all_dcr = get_pairs("systemic_dcr", d)
    rows = [(*ns,*comp(ns,dx)) for ns,dx in zip(random,all_dcr)]
    assert list(column_sums([list(r[2:]) for r in rows])) == t["systemic_pd"]
    print("Systemic DCR complement MH RR/L/U/P",floats(mh(rows)))
    assert rounded(mh(rows)[:3],2)==t["systemic_pd_rr"]
    curr = d["orr_intervals"]
    assert curr["chinese_treated"]["printed_bounds"][1] < curr["chinese_treated"]["point"]
    assert curr["chinese_treated"]["printed_bounds"]==curr["asco_stratified_or"][1:]
    for k,n,key in [(96,301,"asco_rate"),(14,152,"asco_control_rate")]:
        interval=exact_binomial_interval(k,n)
        computed=[100*k/n,*[100*x for x in interval]]
        assert rounded(computed,1)==curr[key]
        print(key,"point/L/U",floats(computed))
    assert all(s["hr"][1] < 1 < s["hr"][2] for s in d["prespecified_subgroups"].values())
    print("All checks passed.")


if __name__ == "__main__":
    data = (json.load(sys.stdin) if "--stdin" in sys.argv
            else json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
    main(data)
