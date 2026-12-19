#!/usr/bin/env python3
"""Exact categorical enumeration and numerical t-tail verification of public summary statistics."""
from decimal import Decimal as D
from pathlib import Path
from math import lgamma, exp, log, log1p, comb
import json

J=json.loads((Path(__file__).parent/'inputs.json').read_text())
def fraction(a,b,x):
    qab=a+b; qap=a+1; qam=a-1
    tiny=1e-290
    def adj(v): return v if abs(v)>tiny else tiny
    c=1.; d=1./adj(1.-qab*x/qap); h=d
    for m in range(1,201):
        m2=2*m
        aa=m*(b-m)*x/((qam+m2)*(a+m2))
        d=1./adj(1.+aa*d); c=adj(1.+aa/c); h*=d*c
        aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d=1./adj(1.+aa*d); c=adj(1.+aa/c)
        delta=d*c; h*=delta
        if abs(delta-1.)<2e-14:return h
    raise RuntimeError("continued fraction did not converge")
def ibeta(a,b,x):
    if x<=0:return 0.
    if x>=1:return 1.
    bt=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):return bt*fraction(a,b,x)/a
    return 1.-bt*fraction(b,a,1.-x)/b
def t_p(t,df):
    t=float(t); v=float(df)
    return ibeta(v/2.,.5,v/(v+t*t))
def t_half(n):
    if n<=0:return 0.
    lo,hi=0,40
    for _ in range(80):
        mid=(lo+hi)/2
        if t_p(mid,n)>.05:lo=mid
        else:hi=mid
    return (hi+lo)/2
half=lambda s:D(".5")*D(10)**-len(s.split(".")[-1]) if "." in s else D(".5")
records={}
for name,t,df,p,ch in J["tests"]:
    tt=abs(D(t)); vv=D(df); plo=t_p(tt+half(t),vv+half(df)); phi=t_p(tt-half(t),vv-half(df))
    pp=p.lstrip("<")
    q={"printed_t_df_p":[t,df,p],"t_tail_center":round(t_p(tt,vv),10),
       "t_tail_with_decimal_t_df_bounds":[round(plo,10),round(phi,10)],
       "p_coherent":(plo<float(pp) if p.startswith("<") else plo<=float(D(pp)+half(pp)) and phi>=float(D(pp)-half(pp)))}
    if ch:
        b,l,u=map(D,ch); bh,lh,uh=map(half,ch)
        gap=abs((l+u)/2-b); tol=bh+(lh+uh)/2
        se=abs(float(b)/float(tt)); c=t_half(float(vv))
        q.update(coefficient_CI_printed=ch,CI_midpoint=str((l+u)/2),
                 CI_centering_gap_after_rounding=str(max(D(0),gap-tol)),
                 implied_CI_using_t_df_and_point=[round(float(b)-c*se,6),round(float(b)+c*se,6)])
    records[name]=q
for k in ["NPI_distress_body","SIB_abstract","nutrition_body"]:assert not records[k]["p_coherent"],k
for k in ["CMAI_primary","NPI_total","NPI_distress_abstract","sMMSE","SIB_body","sedation_subgroup_CMAI","CMAI_sedation_covariate"]:
    assert records[k]["p_coherent"],k
assert J["tests"][1][1:3]==J["tests"][3][1:3]
assert D(records["sedation_subgroup_CMAI"]["CI_centering_gap_after_rounding"])==D("4.105")

def mcn(a,b):
    m=a+b
    return min(1.,2*sum(comb(m,k)for k in range(min(a,b)+1))/2**m)
r=J["trial"]
def bound(a,b,n,A):
    rows=[]
    for m in range(A,n+1):
        for ua in range(n-m+1):
            for ub in range(n-m-ua+1):
                x,y=a-ua,b-ub
                for o in range(max(0,x+y-m),min(x,y)+1):
                    rows.append((mcn(x-o,y-o),m,ua,ub,o,x-o,y-o))
    return dict(admissible_cross_tables=len(rows),max_P=max(u[0]for u in rows),max_P_example=list(max(rows)))
a,b=r["table_TEAE_total_AB"]
b1=bound(a,b,r["analyzed"],r["analyzed"])
b2=bound(a,b,r["analyzed"],r["completed"])
assert b2["max_P"]<float(D(r["CDA_p"])-half(r["CDA_p"]))
assert r["analyzed"]-r["completed"]==r["figure_all_discontinued"]==5
assert r["text_SAE_discontinued"]==sum(r["table_SAEs_AB"])==9>r["figure_all_discontinued"]
print(json.dumps({"student_t":records,"conditional_TEAE_exact_McNemar":{
 "using_paired_38":b1,"allowing_up_to_five_single_phase_records":b2,
 "CDA_implied_pcts_realized":[round(x/r["analyzed"]*100,1)for x in [a,b]]},
 "flow":{"analyzed":r["analyzed"],"completed":r["completed"],"all_discontinuation":r["figure_all_discontinued"],
     "figure_SAE_discontinuation":r["figure_SAE_discontinued"],"main_text_SAE_discontinuation":r["text_SAE_discontinued"],
     "sum_of_period_SEA_incidence":sum(r["table_SAEs_AB"])}},indent=2,ensure_ascii=False))
