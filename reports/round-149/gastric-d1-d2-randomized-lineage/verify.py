#!/usr/bin/env python3
"""Recompute publication aggregates, exclusively from source-values.json."""
import json, math
from collections import Counter
from decimal import Decimal as D
from pathlib import Path

V=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
z=1.959963984540054
def r(x):
    return round(x,9)
def t_p(t,df):
    t=abs(t); n=2048; h=t/n
    norm=math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(df*math.pi)
    def f(x): return norm*(1+x*x/df)**(-(df+1)/2)
    return 1-2*h/3*(f(0)+f(t)+4*sum(f(i*h) for i in range(1,n,2))+2*sum(f(i*h) for i in range(2,n,2)))
def stats(a,n,b,m):
    c,d=n-a,m-b
    den=n*m*(a+b)*(c+d)
    chi=(n+m)*(a*d-b*c)**2/den
    y=(n+m)*max(0,abs(a*d-b*c)-(n+m)/2)**2/den
    pop=a+b
    weights={x: math.comb(n,x)*math.comb(m,pop-x) for x in range(max(0,pop-m),min(n,pop)+1)}
    f=sum(w for w in weights.values() if w<=weights[a])/math.comb(n+m,pop)
    return [r(q) for q in (chi,math.erfc(math.sqrt(chi/2)),y,f)]
s=V["sichuan"]; out={}; metrics={}
n,m=s["n"]; df=n+m-2
for name,a,sd_a,b,sd_b,p in s["metrics"]:
    s1=math.hypot(sd_a,sd_b)/math.sqrt(n)
    t=abs(a-b)/s1
    lo=max(0,abs(a-b)-.1)*math.sqrt(n)/math.hypot(sd_a+.05,sd_b+.05)
    hi=(abs(a-b)+.1)*math.sqrt(n)/math.hypot(sd_a-.05,sd_b-.05)
    metrics[name]={"printed":p,"computed_abs_t":r(t),"round_envelope":[r(lo),r(hi)],"ordinary_p":r(t_p(t,df)),
       "ordinary_p_envelope":[r(t_p(hi,df)),r(t_p(lo,df))],"printed_in_envelope":lo<=p+.0005 and hi>=p-.0005}
blood=metrics["失血量"]; dx=s["distant_y3"]; partial=[(a,b,stats(a,56,b,56)) for a in range(14,22) for b in range(24,34)]
out["sichuan"]={"t":metrics,"incompatible_t_fields":sum(not p["printed_in_envelope"] for p in metrics.values()),
 "p_blood_max_welch_conservative_df55":r(t_p(blood["round_envelope"][0],55)),
 "chi_pearson_p_pearson_chi_yates_fisher":[stats(*s[k][:4]) for k in ("distant_y1","distant_y3","alive_y3")],
 "y3_per_randomized_absolute_pp_range":[r(100*min(a-b for a,b,_ in partial)/56),r(100*max(a-b for a,b,_ in partial)/56)],
 "y3_per_randomized_fisher_range":[min(q[3] for _,_,q in partial),max(q[3] for _,_,q in partial)],
 "y3_distinct_death_allocations":len(partial)}
assert blood["ordinary_p_envelope"][1]<.05 and out["sichuan"]["p_blood_max_welch_conservative_df55"]<.05

h=V["dutch"]; e=[a-b for a,b in zip(h["allocation"],h["not_eligible"])]
c=[a-b for a,b in zip(e,h["noncurative"])]
assert e==h["eligible"] and c==h["curative"]
assert all(p<50 for p in h["os_5y"])
assert V["mrc"]["registered"]-V["mrc"]["excluded"]==sum(V["mrc"]["randomized"])
out["population"]={"dutch_all":sum(h["allocation"]),"dutch_eligible":sum(e),"dutch_curative":sum(c),"dutch_alive_last":sum(h["alive_last"]),"dutch_ca_death_percentage":[r(100*x/y) for x,y in zip(h["ca_deaths"],c)],"uk_randomized":sum(V["mrc"]["randomized"]),"hk_randomized":sum(V["hong_kong"]["randomized"]),"hk_extracted":sum(V["hong_kong"]["review_extraction"])}
out["domestic_review"]=[D(l)<=D(b)<=D(u) for b,l,u in V["domestic_review"]["values"]]
def meta(rows, rand):
    y=[math.log(h) for h,l,u in rows]
    q=[(math.log(u/l)/(2*z))**2 for _,l,u in rows]
    w=[1/a for a in q]; mu=sum(a*b for a,b in zip(w,y))/sum(w)
    Q=sum(a*(b-mu)**2 for a,b in zip(w,y)); df=len(rows)-1
    tau=max(0,Q-df)/(sum(w)-sum(a*a for a in w)/sum(w))
    if rand: w=[1/(v+tau) for v in q]
    mu=sum(a*b for a,b in zip(w,y))/sum(w)
    se=1/math.sqrt(sum(w))
    return {"hr":r(math.exp(mu)),"ci":[r(math.exp(mu-z*se)),r(math.exp(mu+z*se))],
            "Q":r(Q),"I2_percent":r(max(0,1-df/Q)*100),"tau2_DL":r(tau)}
cc=V["cochrane"]
out["cochrane"]={"songun_label":cc["songun_random_label"],"songun_actual_sum_of_print":sum(cc["songun_group_counts"]),"sasako_sum":sum(cc["sasako_actual"]),"printed_five_DL":meta(cc["rows"],True),"four_without_wu_fixed":meta(cc["rows"][:-1],False),"three_europe_fixed":meta([cc["rows"][i] for i in (0,1,3)],False),"unadjusted_wu_variant_DL":meta(cc["rows"][:-1]+[cc["wu_unadjusted"]],True)}
def quantum(s):
    return D(1).scaleb(-(len(s.split(".")[1]) if "." in s else 0))/2
def band(s): return (D(s)-quantum(s),D(s)+quantum(s))
def rmstrow(row):
    t,b,s,l,h,p=row; B,S,L,H,P=map(band,(b,s,l,h,p))
    midpoint=(D(l)+D(h))/2
    midlimits=[(L[0]+H[0])/2,(L[1]+H[1])/2]
    mB=[-B[1],-B[0]]
    lo_wald=float(B[0]/S[1]); hi_wald=float(B[1]/S[0])
    return {"t":t,"estimate":float(D(b)),"center":float(midpoint),"center_range_closed":[float(x) for x in midlimits],
      "positive_above_upper_printed":D(b)>D(h),"positive_strictly_above_upper_after_rounding":B[0]>H[1],
      "negative_sign_band_overlaps_center":max(mB[0],midlimits[0])<=min(mB[1],midlimits[1]),
      "ordinary_wald_p_envelope":[r(math.erfc(hi_wald/math.sqrt(2))),r(math.erfc(lo_wald/math.sqrt(2)))],
      "printed_p_min":float(P[0]),"normal_CI_implied_min_se":r(float((H[0]-L[1])/2)/z)}
rm=V["rmst"]
out["rmst"]={"os":[rmstrow(x) for x in rm["os"]],"css_60":rmstrow(rm["css60"]),"dfs_60":rmstrow(rm["dfs60"])}
assert sum(x["positive_above_upper_printed"] for x in out["rmst"]["os"])==5
assert sum(x["positive_strictly_above_upper_after_rounding"] for x in out["rmst"]["os"])==4
assert all(x["center"]<0 for x in out["rmst"]["os"])
print(json.dumps(out,ensure_ascii=False,indent=2))
