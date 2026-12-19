#!/usr/bin/env python3
"""FOWARC audit supplement: ordinary Wald reconstruction and candidate enumeration."""
from math import ceil, erfc, exp, floor, log, sqrt
from statistics import NormalDist
z=NormalDist().inv_cdf(.975)
def p2(x): return erfc(abs(x)/sqrt(2))

def os_meta():
    x=[(.96,.72,1.26),(.94,.59,1.48),(1.31,.89,1.93)]
    w=[(2*z/(u-l))**2 for h,l,u in x]
    W=sum(w); m=sum(t*v[0] for t,v in zip(w,x))/W; s=W**-.5
    Q=sum(t*(v[0]-m)**2 for t,v in zip(w,x))
    w_percent=[100*t/W for t in w]
    lo,hi=m-z*s,m+z*s
    print("OS raw inverse-variance (%)",w_percent)
    print("OS",m,[lo,hi],"P vs HR=1",p2((m-1)/s))
    print("Q",Q,"P (df 2)",exp(-Q/2))
    assert [round(t,2) for t in w_percent]==[61.06,22.48,16.46]
    assert tuple(round(t,3) for t in (m,lo,hi))==(1.013,.802,1.224)
    assert round(exp(-Q/2),3)==.471 and round(p2((m-1)/s),3)==.903

def odds_wald(a,n,c,m):
    b,d=n-a,m-c
    h=c*b/(a*d); s=sqrt(1/a+1/b+1/c+1/d)
    x=log(h)
    return (h,exp(x-z*s),exp(x+z*s)),p2(x/s),s

def enumerate_tables(total,p0,p1,target):
    h,_,_=target
    run=[]
    for n in range(2,total-5):
        for a in range(max(1,ceil(n*p0[0])), min(n-1,floor(n*p0[1]))+1):
            r=a/(n-a)
            lb,ub=(h-.005)*r,(h+.005)*r
            lb,ub=lb/(1+lb),ub/(1+ub)
            if ub<p1[0] or lb>p1[1]: continue
            for m in range(2,total-n-3):
                for c in range(max(1,ceil(m*max(lb,p1[0]))), min(m-1,floor(m*min(ub,p1[1])))+1):
                    tup,p,s=odds_wald(a,n,c,m)
                    if tuple(round(v,2) for v in tup)==target:
                        run.append(((a,n,c,m),tup,p,s))
    return run

if __name__=="__main__":
    os_meta()
    print("Possible log-Wald midpoint bounds, CI .47–1.56:",sqrt(.465*1.555),sqrt(.475*1.565))
    E=enumerate_tables(328,(.01,.04),(.18,.27),(11.35,1.46,88.31))
    L=enumerate_tables(328,(.045,.11),(.25,.43),(5.80,2.32,14.49))
    out=[(e,l) for e in E for l in L if sum((e[0][1],e[0][3],l[0][1],l[0][3]))==328]
    print("Per-stratum candidates and pairs at n=328:",len(E),len(L),len(out))
    assert len(out)==1
    e,l=out[0]
    assert e[0]==(1,42,18,83) and l[0]==(6,82,38,121)
    print("Early",e[:3],"Late",l[:3])
    m=log(e[1][0]/l[1][0]); s=sqrt(e[3]**2+l[3]**2)
    print("OR ratio / 95% CI / P",exp(m),(exp(m-z*s),exp(m+z*s)),p2(m/s))
