#!/usr/bin/env python3
"""Reproduce ORR/ILD arithmetic, hypothetical block margins, and PFS checks."""
from itertools import product
from math import comb, erfc, sqrt
from pathlib import Path
from statistics import NormalDist
import json

E=json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
N=NormalDist()


def cp(k,n,a=.05):
    def tail(p,b,e):
        return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(b,e+1))
    def solve(f,t):
        lo,hi=0.,1.
        for _ in range(65):
            m=(lo+hi)/2
            if f(m)<t:lo=m
            else:hi=m
        return (lo+hi)/2
    return [solve(lambda p:tail(p,k,n),a/2),
            solve(lambda p:1-tail(p,0,k),1-a/2)]


def diff_interval(k,n,l,m):
    p,q=k/n,l/m
    d=p-q
    w=N.inv_cdf(.975)*sqrt(p*(1-p)/n+q*(1-q)/m)
    return [100*d,100*(d-w),100*(d+w)]


def unique_count(display,n):
    a=[k for k in range(n+1) if round(100*k/n,1)==display]
    assert len(a)==1
    return a[0]


def intersection_range(n,v,h):
    return range(max(0,v+h-n),min(v,h)+1)


def reconstruct(n,v,h,i):
    return [i,v-i,h-i,n-v-h+i]


def compatible_joint_tables(a,b):
    table_pairs=[]
    for i,j in product(intersection_range(*a),intersection_range(*b)):
        c,d=reconstruct(*a,i),reconstruct(*b,j)
        for x,y in zip(c,d):
            r=(x+y)%4
            # Complete 4-blocks have two allocations to each arm.
            # The final prefix of length r has between max(0,r-2)
            # and min(r,2) allocations to each arm.
            if abs(x-y)>min(r,4-r): break
        else: table_pairs.append([c,d])
    return table_pairs


def main():
    t=E["enrollment"]["randomized"]
    a=E["ORR"]
    k,m=a["ASCO_success"]
    v,_=a["journal_printed_success"]
    assert unique_count(a["journal_and_ASCO_printed_percent"][0],t[0])==k
    assert round(100*m/t[1],1)==a["journal_and_ASCO_printed_percent"][1]
    for x,name in ((k,"ASCO"),(v,"journal numerator")):
        c=[100*y for y in cp(x,t[0])]
        d=diff_interval(x,t[0],m,t[1])
        print(f"{name}: rate={100*x/t[0]:.7f}%; CP={c}; risk difference/CI (pp)={d}")
        if x==k:
            assert [round(y,1) for y in c]==a["journal_CI_percent"][0]
            assert [round(y,1) for y in d]==[a["journal_between_arm_RD_pct"],*a["journal_RD_interval_pct"]]
    assert [round(100*y,1) for y in cp(m,t[1])]==a["journal_CI_percent"][1]
    ns=E["enrollment"]["treated_safety"][0]
    s=E["safety"]
    g1=unique_count(s["journal_grade_1_pct"],ns);g2=unique_count(s["journal_grade_2_pct"],ns)
    ge3=unique_count(s["ASCO_grade_3_plus_percent"],ns)
    assert g1+g2==unique_count(s["ASCO_grade_1_2_percent"],ns)
    assert g1+g2+ge3==s["journal_any_count"]==s["ARX_ILD_ASCO_any_count"]+1
    print("ILD component reconstruction:",[g1,g2,ge3])
    v=E["stratification"]
    bc=[compatible_joint_tables(*v[x]) for x in ("table_1_rows","figures_3_and_5_rows")]
    assert [len(x) for x in bc]==[0,89]
    print("Compatible single-stream four-block hypothetical joint tables:",[len(x) for x in bc])
    p=E["PFS"]
    assert [i-j for i,j in zip(t,p["central_last_plotted_censor_count"])]==p["central_event_count"]
    d=E["designs"]
    for n in (d["preplanned_second_pfs_events"],d["actual_second_pfs_events"]):
        # Symmetric one-sided Lan-DeMets OBF-type spending. First interim
        # was an ORR futility check; simplified nominal boundary proxy.
        f=n/d["primary_event_design"]
        b=2*erfc(N.inv_cdf(1-.025/2)/sqrt(2*f))
        print(f"second look: {n}/{d['primary_event_design']} -> {b:.8f}")
        if n==d["actual_second_pfs_events"]:
            assert round(b,4)==d["published_second_double_tail_nominal"]
    assert sum(p["central_event_count"])==d["actual_second_pfs_events"]

if __name__=="__main__":
    main()
