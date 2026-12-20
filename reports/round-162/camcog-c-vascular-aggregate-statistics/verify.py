#!/usr/bin/env python3
"""Recompute published CAMCOG-C aggregate tables, without network."""

import json
from fractions import Fraction as R
from itertools import product
from math import exp, lgamma, log, log1p, sqrt
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))


def show(x, digits=13):
    return round(float(x),digits)


def window(p):
    s = str(p)
    h = R(1,2*10**len(s.partition(".")[2]))
    return R(s)-h, R(s)+h


def ceil(x):
    return -(-x.numerator//x.denominator)


def floor(x):
    return x.numerator//x.denominator


def between(ns, means):
    # The pairwise expression preserves exact rational arithmetic.
    return sum(ns[i]*ns[j]*(means[i]-means[j])**2
               for i in range(len(ns)) for j in range(i+1,len(ns)))/sum(ns)


def ftail_2df(f,df):
    return exp(-df/2*log1p(2*float(f)/df))


def complete_anova(groups, f_print):
    ns = [q["n"] for q in groups]
    N = sum(ns)
    mus = [R(q["mean"]) for q in groups]
    sds = [R(q["sd"]) for q in groups]
    B = between(ns,mus)
    W = sum((n-1)*s*s for n,s in zip(ns,sds))
    f = B*(N-3)/(2*W)
    # Bound every squared mean difference separately; all group mean intervals
    # are separated. This deliberately admits wider combinations than required.
    B0=B1=R(0)
    for i,j in [(0,1),(0,2),(1,2)]:
        mi = window(groups[i]["mean"]); mj = window(groups[j]["mean"])
        diff = [abs(a-b) for a,b in product(mi,mj)]
        B0 += R(ns[i]*ns[j],N)*min(diff)**2
        B1 += R(ns[i]*ns[j],N)*max(diff)**2
    W0 = sum((n-1)*window(q["sd"])[0]**2 for n,q in zip(ns,groups))
    W1 = sum((n-1)*window(q["sd"])[1]**2 for n,q in zip(ns,groups))
    f0 = B0*(N-3)/(2*W1); f1 = B1*(N-3)/(2*W0)
    assert f0 > window(f_print)[1]
    return {
        "n":N,"df":[2,N-3],
        "ss_between":show(B),"ss_within":show(W),"F_from_nominal_printed_moments":show(f),
        "F_range_allowing_each_input_half_last_place": [show(f0),show(f1)],
        "P_from_nominal_printed_moments":ftail_2df(f,N-3),
        "P_range_allowing_each_input_half_last_place":[ftail_2df(f1,N-3),ftail_2df(f0,N-3)],
        "P_if_taking_the_printed_F_as_given":ftail_2df(R(f_print),N-3),
    }


def signed_int_window(a,b):
    return range(ceil(a),floor(b)+1)


def group_candidates(g,L):
    # If the integer L-point score has only been linearly converted to a
    # 100-point scale, the equivalent raw mean and SD use factor L/100.
    c = R(L,100)
    mu0,mu1 = (m*c for m in window(g["mean"]))
    sd0,sd1 = (s*c for s in window(g["sd"]))
    out = []
    for n in range(2,g["n"]+1):
        for S in signed_int_window(n*mu0,n*mu1):
            if not 0<=S<=n*L:
                continue
            X = R(S*S,n)
            a=ceil(X+(n-1)*sd0*sd0); b=floor(X+(n-1)*sd1*sd1)
            # Loosened support bounds; retain score-square integer parity.
            a += (S-a)%2
            b -= (b-S)%2
            if a<=b:out.append((n,S,a,b))
    return out


def integer_grid(groups, F_print, P_print, L):
    rows=[group_candidates(g,L) for g in groups]
    flo,fhi=window(F_print); plo,phi=map(float,window(P_print))
    hitF,hitFP=0,0
    NsF=set(); NsFP=set(); combinations=0
    closest = None
    for tri in product(*rows):
        combinations += 1
        ns,S,lo,hi=zip(*tri)
        N=sum(ns); df=N-3; S0=sum(S)
        X=sum(R(si*si,ni) for si,ni in zip(S,ns))
        B=X-R(S0*S0,N)
        D=B*df/2
        if D <= 0:
            continue
        Q0=sum(lo); Q1=sum(hi)
        target=X+D/R(F_print)
        for Q in {max(Q0,min(Q1,integer)) for integer in 
                  (S0+2*floor((target-S0)/2),S0+2*ceil((target-S0)/2),Q0,Q1)}:
            if Q>X:
                fc=D/(Q-X); distance=abs(fc-R(F_print))
                if closest is None or distance<closest[0]:
                    closest=(distance,N,fc)
        a=max(Q0,ceil(X+D/fhi)); b=min(Q1,floor(X+D/flo))
        a+=(S0-a)%2; b-=(b-S0)%2
        if a>b:
            continue
        hitF+=1; NsF.add(N)
        for Q in range(a,b+1,2):
            fc=D/(Q-X)
            if plo<=ftail_2df(fc,df)<=phi:
                hitFP+=1;NsFP.add(N)
                break
    assert closest is not None
    return {
        "raw_integer_scale_max_before_linear_map_to_100":L,
        "compatible_nominal_integer_mean_sums":[
            len(signed_int_window(g["n"]*window(g["mean"])[0]*R(L,100),
                                  g["n"]*window(g["mean"])[1]*R(L,100))) for g in groups],
        "group_n_and_moment_interval_options":[len(a) for a in rows],
        "group_box_triples_checked":combinations,
        "triples_with_F_compatible":hitF,
        "candidate_total_n_from_F_if_any":sorted(NsF),
        "triples_with_F_and_P_compatible":hitFP,
        "candidate_total_n_from_both_if_any":sorted(NsFP),
        "closest_relaxed_grid_F":show(closest[2]),
        "closest_relaxed_grid_F_gap":show(closest[0]),
    }


def beta_fraction(a,b,x):
    # Continued fraction for incomplete beta, with conservative tolerance.
    tiny=1e-300
    mmax=20000
    c=1.0
    d=1-(a+b)*x/(a+1)
    if abs(d)<tiny:d=tiny
    d=1/d; h=d
    for m in range(1,mmax+1):
        k=2*m
        aa=m*(b-m)*x/((a+k-1)*(a+k))
        d=1+aa*d
        if abs(d)<tiny:d=tiny
        c=1+aa/c
        if abs(c)<tiny:c=tiny
        d=1/d; h*=d*c
        aa=-(a+m)*(a+b+m)*x/((a+k)*(a+k+1))
        d=1+aa*d
        if abs(d)<tiny:d=tiny
        c=1+aa/c
        if abs(c)<tiny:c=tiny
        d=1/d; delta=d*c; h*=delta
        if abs(delta-1)<2e-14:
            return h
    raise ArithmeticError("incomplete beta continued fraction did not converge")


def ibeta(a,b,x):
    if x<=0:return 0.0
    if x>=1:return 1.0
    y=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):
        return y*beta_fraction(a,b,x)/a
    return 1-y*beta_fraction(b,a,1-x)/b


def corr_p(abs_r,n):
    # Equal to the ordinary two-sided zero-correlation Student t test.
    return ibeta((n-2)/2,0.5,1-float(abs_r)**2)


def range_p(r,n):
    lo,hi=window(r)
    assert hi<0
    return corr_p(-lo,n),corr_p(-hi,n)


def correlation(r,P,maxn,ns):
    a,b=map(float,window(P))
    possible=[]
    for n in range(3,maxn+1):
        lo,hi=range_p(r,n)
        if max(a,lo)<=min(b,hi):
            possible.append(n)
    return {
        "reported_P_interval":[a,b],
        "candidate_n_at_or_below_given_bound":possible,
        "illustrative_cases":{str(n):{"P_value":corr_p(abs(R(r)),n),
                                   "P_range_under_r_rounding":list(range_p(r,n))}
                              for n in sorted(set(ns))},
    }


def analyze():
    a=DATA["cao2020"]
    b=DATA["zhou2014"]
    t=a["table2"]
    grid15=integer_grid(t["groups"],t["F"],t["P"],105)
    grid07=integer_grid(t["groups"],t["F"],t["P"],107)
    grid00=integer_grid(t["groups"],t["F"],t["P"],100)
    assert grid00["triples_with_F_compatible"]==grid07["triples_with_F_compatible"]==0
    assert grid15["candidate_total_n_from_both_if_any"]==[69]
    r=a["section2_3_total_score"]
    rr=correlation(r["r"],r["P"],r["comparison_n_including_controls"],
                   [27,28,*r["patient_groups_n"],r["case_n"],r["comparison_n_including_controls"]])
    assert rr["candidate_n_at_or_below_given_bound"]==[]
    assert rr["illustrative_cases"]["27"]["P_range_under_r_rounding"][0]>rr["reported_P_interval"][1]
    assert rr["illustrative_cases"]["28"]["P_range_under_r_rounding"][1]<rr["reported_P_interval"][0]
    # p(n) decreases in n for fixed nonzero |r|: beta(a,1/2) shifts
    # stochastically right as a=(n-2)/2 increases. Adjacent ranks suffice.
    nn = b["cases_n"]+b["control_n"]
    zs=correlation(b["r"],b["P"],nn,[b["cases_n"],nn])
    assert min(zs["candidate_n_at_or_below_given_bound"])>b["cases_n"] and nn in zs["candidate_n_at_or_below_given_bound"]
    out={"round":DATA["round"],"cao_total_score_nominal_anova":complete_anova(t["groups"],t["F"]),
         "cao_integer_total_score_scale_sensitivity": [grid00,grid07,grid15],
         "cao_pearson_total_score":rr,"zhou_total_score_using_ordinary_t_approximation":zs}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    analyze()
