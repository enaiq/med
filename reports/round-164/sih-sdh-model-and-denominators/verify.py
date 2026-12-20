#!/usr/bin/env python3
"""Offline replay using only published aggregate numbers and a synthetic SEM witness."""
import json
from fractions import Fraction as Q
from math import comb, erfc, exp, lgamma, log, pi, sqrt

Z975 = 1.9599639845400536

def nearest(value, tick, scale):
    return Q(2*tick-1, 2*scale) <= value < Q(2*tick+1, 2*scale)

def matching_rate(n, tick, scale=1000):
    return [x for x in range(n+1) if nearest(Q(x,n),tick,scale)]

def cutoff_test():
    test = [[p,114-p,tp,tn] for p in range(1,114)
            for tp in matching_rate(p,421) for tn in matching_rate(114-p,965)]
    assert test == [[57,57,24,55]]
    train = [matching_rate(101-57,438),matching_rate(474-57,965)]
    total = [matching_rate(101,434),matching_rate(474,963)]
    assert train == total == [[],[]]
    return dict(test=test, train_denominators=[44,417],train_numerators=train,
                total_denominators=[101,474],total_numerators=total,
                nearest_total_sensitivity=float(Q(44,101)),
                closest_total_specificity=float(Q(456,474)))

def log_wald(a,b,c,d):
    o = a*d/(b*c)
    se = sqrt(1/a+1/b+1/c+1/d)
    return o, exp(log(o)-Z975*se), exp(log(o)+Z975*se), erfc(abs(log(o)/se)/sqrt(2))

def wald_subset(caps, displayed):
    otick, low, high = displayed
    ns = []
    for a in range(1,caps[0]+1):
        for b in range(1,caps[1]+1):
            for c in range(1,caps[2]+1):
                u = 200*a
                dl = max(1, ((2*otick-1)*b*c+u-1)//u)
                dh = min(caps[3], ((2*otick+1)*b*c+u-1)//u-1)
                for d in range(dl,dh+1):
                    o,l,h,_ = log_wald(a,b,c,d)
                    if (low-.5 <= 100*l < low+.5 and high-.5 <= 100*h < high+.5):
                        ns.append(a+b+c+d)
    _,l0,h0,_ = log_wald(*caps)
    assert nearest(Q(caps[0]*caps[3],caps[1]*caps[2]),otick,100)
    assert low-.5 <= 100*l0 < low+.5 and high-.5 <= 100*h0 < high+.5
    return dict(full_table=list(caps), reported_hundredths=list(displayed),
                full_wald=log_wald(*caps), min_n=min(ns),max_n=max(ns),
                distinct_n=len(set(ns)),all_compatible_tables=len(ns),
                compatible_with_training_cap=sum(n<=461 for n in ns))

def score_grid():
    triples = [(a,b,c) for a in range(2) for b in range(2) for c in range(2)]
    values = sorted((1/(1+exp(-(-6.461+1.623*a+2.631*b+3.314*c))), [a,b,c])
                    for a,b,c in triples)
    m = [(values[j][0]+values[j+1][0])/2 for j in (6,5)]
    assert nearest(Q(m[0]),563,1000) and nearest(Q(m[1]),276,1000)
    state = {tuple(k):p for p,k in values}
    assert [k for k,p in state.items() if p >= .563] == [(1,1,1)]
    assert [k for k,p in state.items() if p >= .276] == [(0,1,1),(1,1,1)]
    return dict(score_grid_ascending=values,published_midpoint_candidates=m)

def t_two_sided(t, df):
    n=8192
    x=abs(t)
    d=x/n
    k=exp(lgamma((df+1)/2)-lgamma(df/2)-.5*log(df*pi))
    def f(v):
        return k*(1+v*v/df)**(-(df+1)/2)
    area=(f(0)+f(x)+sum((2 if i%2==0 else 4)*f(d*i) for i in range(1,n)))*d/3
    return 1-2*area

def group_stats(m0,s0,m1,s1):
    n0,n1=24,51
    n=n0+n1
    mean=(n0*m0+n1*m1)/n
    w=(n0-1)*s0*s0+(n1-1)*s1*s1
    variance=(w+n0*n1/n*(m0-m1)**2)/(n-1)
    pooled_t=abs(m0-m1)/sqrt(w/(n-2)*(1/n0+1/n1))
    welch_t=abs(m0-m1)/sqrt(s0*s0/n0+s1*s1/n1)
    return dict(mean=mean,sd=sqrt(variance),pooled_t=pooled_t,
                pooled_p=t_two_sided(pooled_t,n-2),welch_t=welch_t)

def kappa_grid():
    n,p,q=31,27,29
    chance=p*q+(n-p)*(n-q)
    out=[]
    for tp in range(max(0,p+q-n),min(p,q)+1):
        fp=q-tp
        fn=p-tp
        tn=n-tp-fp-fn
        kap=Q(n*(tp+tn)-chance,n*n-chance)
        out.append(dict(matrix_tp_fp_fn_tn=[tp,fp,fn,tn],kappa=float(kap),
                        agreement=float(Q(tp+tn,n)),matched=nearest(kap,635,1000)))
    assert [x["matrix_tp_fp_fn_tn"] for x in out if x["matched"]]==[[27,2,0,2]]
    _,fp,fn,_=next(x["matrix_tp_fp_fn_tn"] for x in out if x["matched"])
    p=min(Q(1),2*Q(sum(comb(fp+fn,j) for j in range(min(fp,fn)+1)),2**(fp+fn)))
    assert p==Q(1,2)
    return dict(table_candidates=out,exact_mcnemar_2sided=float(p))

ors = {
    "female":wald_subset((51,50,352,122),(35,23,55)),
    "diabetes":wald_subset((6,95,9,465),(326,113,938)),
    "prior_treatment":wald_subset((96,5,412,62),(289,113,738)),
}
assert [(v["min_n"],v["all_compatible_tables"],v["compatible_with_training_cap"])
        for v in ors.values()] == [(501,335,0),(539,7,0),(547,6,0)]
sd=group_stats(9.58,1.77,8.41,.63)
assert 1.24 <= sd["sd"] < 1.25 and sd["welch_t"] > 3
low=group_stats(9.575,1.765,8.415,.625)["sd"]
high=group_stats(9.585,1.775,8.405,.635)["sd"]
assert high < 1.26 < 6.115
sem=group_stats(9.581,1.773*sqrt(24),8.411,.630*sqrt(51))
sem_witness = all(nearest(Q(sem[k]),v,100) for k,v in
                  [("mean",879),("sd",612),("pooled_t",77),("pooled_p",44)])
assert sem_witness
assert nearest(Q(erfc(1.895/sqrt(2))),58,1000)
print(json.dumps(dict(
    validation=cutoff_test(),
    whole_AUC=dict(point=.790,CI=[.804,.885],min_rounding_gap=float(Q(804,1000)-Q(790,1000)-Q(1,1000))),
    univariate_log_wald=ors,
    prediction_grid=score_grid(),
    beijing_table1=dict(n=[24,51],stay_SD_interpretation=sd,stay_SD_rounding_range=[low,high],
        SEM_compatibility_example=dict(printed_group_means=[9.581,8.411], hypothetical_group_SEMs=[1.773,.630], implied=sem),
        csf_protein_z_as_printed_p=erfc(9.04/sqrt(2)),
        csf_protein_decimal_shift_candidate_p=erfc(.904/sqrt(2)),
        glucose_z_control_p=erfc(1.895/sqrt(2)),
        enhancement_full_enrolled=float(Q(28,75)),
        enhancement_completed_contrast=float(Q(28,58))),
    shanghai_agreement=kappa_grid()),sort_keys=True,indent=2))
