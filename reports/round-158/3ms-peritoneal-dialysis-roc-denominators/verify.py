#!/usr/bin/env python3
"""Reproduce published rounded 3MS ROC coordinates using integer aggregates only."""
import json
import math
from fractions import Fraction as F
from pathlib import Path


def num(x):
    return round(float(x), 8)


def rounded_box(text):
    v = F(text)
    e = F(1, 2 * 10 ** len(text.partition(".")[2]))
    return v-e, v+e


def possible_k(n, printed_percent):
    l, h = rounded_box(printed_percent)
    return list(range(max(0, math.ceil(n*l/100)), min(n, math.floor(n*h/100))+1))


def fits_printed(value, printed):
    l,h = rounded_box(printed)
    return l <= value <= h


class ExactBinomial:
    def __init__(self, nmax):
        self.logf = [0.0]
        for k in range(1, nmax+1):
            self.logf.append(self.logf[-1]+math.log(k))

    def tail(self, n, k, p):
        # Evaluated via log-combinations and compensated summation.
        if k <= 0 or p >= 1:
            return 1.0
        if k > n or p <= 0:
            return 0.0
        lp, lq = math.log(p), math.log1p(-p)
        fn = self.logf
        return math.fsum(math.exp(fn[n]-fn[i]-fn[n-i]+i*lp+(n-i)*lq) for i in range(k,n+1))

    def bracket_contains_limit(self, n, k, endpoint, prob):
        lo,hi = rounded_box(endpoint)
        tol = 2e-12
        return self.tail(n,k,float(lo/100)) <= prob+tol and self.tail(n,k,float(hi/100)) >= prob-tol

    def aligns(self, n, k, printed_pair):
        if k == 0:
            lower = fits_printed(0, printed_pair[0])
        else:
            lower = self.bracket_contains_limit(n,k,printed_pair[0],.025)
        if k == n:
            upper = fits_printed(100, printed_pair[1])
        else:
            upper = self.bracket_contains_limit(n,k+1,printed_pair[1],.975)
        return lower and upper

    def quantile(self,n,k,prob):
        lo,hi = 0.0,1.0
        for i in range(42):
            mid = (lo+hi)/2
            if self.tail(n,k,mid) < prob:
                lo=mid
            else:
                hi=mid
        return (lo+hi)/2

    def ci(self,n,k):
        lo = 0.0 if k == 0 else self.quantile(n,k,.025)
        hi = 1.0 if k == n else self.quantile(n,k+1,.975)
        return [num(100*lo),num(100*hi)]


def audit(steps, side, limit, engine):
    clist = [row[side+"_ci"] for row in steps]
    plist = [row[side] for row in steps]
    cutlist = [row["threshold_le"] for row in steps]
    all_point, joint_rows = [], [[] for _ in steps]
    for n in range(1, limit+1):
        possible = [possible_k(n, p) for p in plist]
        if all(possible):
            all_point.append(n)
        for ix, ks in enumerate(possible):
            for k in ks:
                if engine.aligns(n,k,clist[ix]):
                    joint_rows[ix].append((n,k))
    visible_rows_by_n = {
        n:[j for j, row in enumerate(joint_rows) if any(p[0]==n for p in row)]
        for n in set(pair[0] for row in joint_rows for pair in row)
    }
    qualify = [(n, hits) for n,hits in sorted(visible_rows_by_n.items()) if len(hits) >= 2]
    assert len(qualify) == 1, (side, qualify)
    n, hits = qualify[0]
    chosen, restored = [], []
    for j,c in enumerate(clist):
        if j in hits:
            [k] = [k for nn,k in joint_rows[j] if nn==n]
        else:
            ks = [k for k in range(n+1) if engine.aligns(n,k,c)]
            assert len(ks)==1
            [k]=ks
            restored.append({
                "threshold_le":cutlist[j],
                "published_percent":plist[j],
                "same_denominator_matches_interval_only":k,
                "reconstructed_percent":num(F(100*k,n)),
                "reconstructed_interval_percent":engine.ci(n,k),
            })
        chosen.append(k)
    return {
        "point_coherent_denominators_up_to_eligible":all_point,
        "rate_and_interval_pairs_by_cutoff":joint_rows,
        "interval_coherent_denominator":n,
        "compatible_numerators":chosen,
        "exact_rate_and_interval_cells":len(hits),
        "interval_only_cells":restored,
    }


def main():
    s=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    h=s["original"]
    nmax=h["eligible"]
    eng=ExactBinomial(nmax)
    assert h["table12_ci_3ms"] + h["table12_no_ci_3ms"] == h["completed"]
    assert fits_printed(F(100*h["table12_ci_3ms"], h["completed"]),h["aggregate_ci_percent"])
    out=[]
    for d in s["domains"]:
        steps=d["knots"]
        a=audit(steps,"sens",nmax,eng)
        b=audit(steps,"spec",nmax,eng)
        n_a,n_b=a["interval_coherent_denominator"],b["interval_coherent_denominator"]
        ja=[F(row["sens"])/100+F(row["spec"])/100-1 for row in steps]
        jb=[F(x,n_a)+F(y,n_b)-1 for x,y in zip(a["compatible_numerators"],b["compatible_numerators"])]
        u=[row["threshold_le"] for row in steps]
        best=lambda v:u[max(range(len(v)),key=lambda i:v[i])]
        assert fits_printed(ja[u.index(d["named_optimal_cutoff"])],d["printed_youden"])
        out.append({
            "key":d["key"],"table2_domain_positive":d["table2_domain_positive"],
            "sens":a,"spec":b,"joint_denominator":n_a+n_b,
            "joint_minus_445":n_a+n_b-h["completed"],
            "joint_minus_455":n_a+n_b-h["adjacent_results_number"],
            "published_point_youden_by_cutoff":[num(j) for j in ja],
            "interval_aligned_youden_by_cutoff":[num(j) for j in jb],
            "max_youden_cutoff_printed_points":best(ja),
            "max_youden_cutoff_interval_points":best(jb),
        })
    expected=[(138,327),(313,164),(96,360),(74,405),(222,238)]
    assert [(x["sens"]["interval_coherent_denominator"],x["spec"]["interval_coherent_denominator"]) for x in out]==expected
    assert all(x["joint_minus_445"]>0 and x["joint_minus_455"]>0 and x["joint_denominator"]<=h["consented"] for x in out)
    assert [x["spec"]["interval_only_cells"][0]["same_denominator_matches_interval_only"]
            for x in out if x["spec"]["interval_only_cells"]]==[289,115]
    match=sum(x[z]["exact_rate_and_interval_cells"] for x in out for z in ("sens","spec"))
    assert match==28 and out[2]["max_youden_cutoff_printed_points"]==81 and out[2]["max_youden_cutoff_interval_points"]==82
    print(json.dumps({"all_domains":out,"point_and_ci_cells":match,
          "rate_ci_total_cells":30,"full_sample_case_fraction_percent":num(F(10500,445))},
          ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
