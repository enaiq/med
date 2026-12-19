#!/usr/bin/env python3
"""Xu 2026：两侧 Pearson 零相关检验的显著门槛与检出功效。"""
import math

def t_abs_p(t, df):
    """Student t 双侧概率：将 0..t 变换为 0..u，Simpson 求积。"""
    u=abs(t)/math.sqrt(df+t*t)
    k=4096
    h=u/k
    z=lambda i:(1-(i*h)**2)**(df/2-1)
    v0=z(0)+z(k)
    s=math.fsum((4 if i%2 else 2)*z(i) for i in range(1,k))
    c=2*math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(math.pi)
    return 1-c*h*(v0+s)/3

def bisect(f,a,b,n=32):
    lo,hi=a,b
    f0=f(lo)
    for _ in range(n):
        m=(lo+hi)/2
        if f(m)*f0>0:lo=m
        else:hi=m
    return (lo+hi)/2

def chi_grid(df,h,max_q=120):
    q=df/2
    logconst=-(math.lgamma(q)+q*math.log(2))
    num=round(max_q/h)
    return [(i*h,math.exp(logconst+(q-1)*math.log(i*h)-(i*h)/2)*
             ((1 if i==num else 4 if i%2 else 2)*h/3))
            for i in range(1,num+1)]

def power_for_r(rcrit,n,alpha=.05,power_target=.8):
    df=n-2
    tcrit=bisect(lambda t:t_abs_p(t,df)-alpha,1,4)
    r_at_null=tcrit/math.sqrt(tcrit*tcrit+df)
    sqrt2=math.sqrt(2)
    def make_power(h):
        q1=chi_grid(n-1,h)
        q2=chi_grid(n-2,h)
        a=[(math.sqrt(q),w) for q,w in q1]
        b=[(tcrit*math.sqrt(q/(n-2)),w) for q,w in q2]
        assert abs(sum(w for q,w in a)-1)<1e-8
        assert abs(sum(w for q,w in b)-1)<1e-8
        def pf(rho):
            k=rho/math.sqrt(1-rho*rho)
            return math.fsum(w1*math.fsum(w2*.5*(math.erfc((qv-k*uv)/sqrt2)+
                                                math.erfc((qv+k*uv)/sqrt2))
                  for qv,w2 in b) for uv,w1 in a)
        return pf
    first=make_power(.5)
    final=make_power(.25)
    alternative_power=final(rcrit)
    root=bisect(lambda r:final(r)-power_target,.2,.9,22)
    assert abs(first(rcrit)-alternative_power)<3e-8
    assert abs(final(0)-alpha)<1e-8
    return {"n":n,"alpha_two_sided":alpha,"target_power":power_target,"df":df,
            "student_t_critical":round(tcrit,9),"sample_r_for_rejecting_null":round(r_at_null,9),
            "published_detectable_r":rcrit,"power_at_true_rho_equal_to_published":round(alternative_power,9),
            "true_rho_for_target_power":round(root,8),"null_power_numerical_control":round(final(0),9),
            "model":"iid bivariate normal; exact conditional normal/chi-square integral numerically evaluated"}
