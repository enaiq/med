#!/usr/bin/env python3
"""Check the public numeric copies, denominators, and endpoint bounds."""
from argparse import ArgumentParser
import json
from math import comb, log, sqrt
from pathlib import Path
import re
from statistics import NormalDist
from subprocess import check_output

E=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
Z=NormalDist()


def rounded(x, decimals=1):
    return round(float(x), decimals)


def binom_interval(k, n, alpha=.05):
    def tail(p,a,b):
        return sum(comb(n,x)*p**x*(1-p)**(n-x) for x in range(a,b+1))
    def bisect(fun, target):
        lo,hi=0.,1.
        for _ in range(65):
            mid=(lo+hi)/2
            if fun(mid)<target:
                lo=mid
            else:
                hi=mid
        return (lo+hi)/2
    return (0. if k==0 else bisect(lambda p: tail(p,k,n),alpha/2),
            1. if k==n else bisect(lambda p:1-tail(p,0,k),1-alpha/2))


def wald_rate_ci(k,n):
    p=k/n
    s=sqrt(p*(1-p)/n)*Z.inv_cdf(.975)
    return [100*(p-s),100*(p+s)]


def smoke_pdf(path,target):
    raw=check_output(["pdftotext","-layout",str(path),"-"]).decode("utf-8")
    text=re.sub(r"\s+","",raw)
    blocks=re.findall(r"联合治疗组和伊立替康组ORR.*?序贯西妥昔单抗β组的DOR为148天",text)
    nums=[[float(s) for s in re.findall(r"[0-9]+(?:\.[0-9]+)?",b)] for b in blocks]
    assert len(nums)>=2 and all(nx==target for nx in nums), nums
    print("NHSA PDF numeric blocks:",len(nums), "matching ordered tokens:",len(target))


def main():
    p=ArgumentParser()
    p.add_argument("--nhsa-pdf",type=Path)
    args=p.parse_args()
    n=E["nhsa_dossier"]
    a,b=n["rows"]
    s=E["second_line"];q=s["sequential"]
    src=s["published_ORR_percent"]+[q["pr_percent"],*q["pr"],q["sd_percent"],*q["sd"],*s["med_pfs_days"],q["med_pfs_days"],*s["med_dor_days"],q["med_dor_days"]]
    assert a["numeric_tokens"]==b["numeric_tokens"]==src
    if args.nhsa_pdf:
        smoke_pdf(args.nhsa_pdf,src)
    print("Matched second-line origin and two NHSA rows:", len(src), "ordered numeric tokens")
    c=E["first_line"];h=n["official_companion"]
    nomN=[sum(t) for t in c["bv_rows"]]
    R=[sum(t[:2]) for t in c["bv_rows"]]; D=[sum(t[:3]) for t in c["bv_rows"]]
    for x,pct,ci in [(R,c["reported_ORR_percent"],c["reported_ORR_CI_percent"]),(D,c["reported_DCR_percent"],c["reported_DCR_CI_percent"])]:
        assert [rounded(100*k/n0) for k,n0 in zip(x,nomN)]==pct
        assert [[rounded(y) for y in wald_rate_ci(k,n0)] for k,n0 in zip(x,nomN)]==ci
    assert [[rounded(y,2) for y in wald_rate_ci(k,n0)] for k,n0 in zip(R,nomN)]==h["ORR_ci_percent"]
    print("ORR BIRC effective denominators:",nomN,"rates",[round(100*x/n0,6) for x,n0 in zip(R,nomN)])
    print("ORR observed successes per FAS:",[round(100*x/n0,6) for x,n0 in zip(R,c["fas"])])
    miss=[z-y for z,y in zip(c["fas"],nomN)]
    print("ORR percentage-point bounds with only unlisted patients at extremes:",
          round(100*(R[0]/c["fas"][0]-(R[1]+miss[1])/c["fas"][1]),6),
          round(100*((R[0]+miss[0])/c["fas"][0]-R[1]/c["fas"][1]),6))
    intervals=[[rounded(100*y,2) for y in binom_interval(k,n0)] for k,n0 in zip(s["responders"],s["population_for_efficacy"])]
    assert intervals==[[28.22,38.54],[8.10,18.91]]
    assert s["published_ORR_percent"][1]>s["published_ORR_interval_percent"][1][1]
    print("Second-line exact ORR intervals:",intervals)
    PFS=c["pfs_stat_variants"][0]
    assert [rounded(r[0]) for r in h["PFS_months_CI"]]==PFS["months"]
    assert h["PFS_hr_ci"]==PFS["hr_ci"] and h["PFS_p"]==PFS["p"]
    assert h["OS_hr_ci"]==c["hr_CI_OS"] and h["OS_p"]==c["p_OS"]
    assert [[rounded(x*365.25/30) for x in group] for group in h["OS_yr_CI"]]==c["med_month_OS_CI"]
    print("Time-unit bridge: all six OS points round to Table 2.")
    excluded=[max(0,d-n0) for d,n0 in zip(c["os_deaths"],PFS["events"])]
    assert excluded==[6,24]
    print("Minimum OS observed death records outside primary PFS events:", excluded)
    k=sum(PFS["events"])
    assert k==175
    print(f"BIRC events {k}/{c['planned_events_for_power']} ({100*k/c['planned_events_for_power']:.6f}%)")
    for m in [c["planned_events_for_power"],k]:
        mu=-log(c["assumed_HR"])*sqrt(m/4)
        fixed=Z.inv_cdf(.975)
        print(f"Schoenfeld approximation only: events={m}, power={Z.cdf(mu-fixed)+Z.cdf(-fixed-mu):.4f}")


if __name__=="__main__":
    main()
