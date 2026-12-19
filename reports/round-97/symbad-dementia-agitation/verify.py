#!/usr/bin/env python3
"""Only public counts and moments. Two-sided probability-order Fisher and conservative rounding."""
from fractions import Fraction as Q
from math import comb, exp, lgamma, log, log1p, sqrt
from pathlib import Path
import json

p=Path(__file__).with_name("inputs.json")
d=json.loads(p.read_text())
def f(x): return Q(str(x))
def rd(x): return round(float(x),9)
def pair(x): return list(map(rd,x))
def intersect(a,b): return max(a[0],b[0])<=min(a[1],b[1])
def i2(a,quant=Q(1,200)): return (f(a)-quant,f(a)+quant)
def diff(a,b): return [x-y for x,y in zip(a,b)]
def plus(a,b): return [x+y for x,y in zip(a,b)]
def risk(x,n): return [rd(100*a/b) for a,b in zip(x,n)]

def sym(ci):
    """All three values rounded independently; interval endpoints allowed at ties."""
    e,l,u=map(f,ci)
    center=(l+u)/2
    return {"center":rd(center),"absolute_center_difference":rd(abs(e-center)),
            "rounding_feasible":abs(e-center)<=Q(1,100),
            "lower_implied_by_rounded_estimate_and_upper":pair([2*e-u-Q(3,200),2*e-u+Q(3,200)])}

def betacf(a,b,x):
    qab,qap,qam=a+b,a+1,a-1
    c=1.0
    z=1.0-qab*x/qap
    def nz(t): return t if abs(t)>=1e-30 else 1e-30
    z=1/nz(z)
    h=z
    for m in range(1,401):
        m2=2*m
        aa=m*(b-m)*x/((qam+m2)*(a+m2))
        z=1/nz(1+aa*z)
        c=nz(1+aa/c)
        h*=z*c
        aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        z=1/nz(1+aa*z)
        c=nz(1+aa/c)
        delta=z*c
        h*=delta
        if abs(delta-1)<1e-13:return h
    raise AssertionError("continued fraction did not converge")

def ibeta(a,b,x):
    if x==0 or x==1:return x
    w=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):return w*betacf(a,b,x)/a
    return 1-w*betacf(b,a,1-x)/b

def tcrit(df):
    lo,hi=1.,5.
    for _ in range(90):
        mid=(lo+hi)/2
        if ibeta(df/2,.5,df/(df+mid*mid))>.05:lo=mid
        else:hi=mid
    return (lo+hi)/2

def difference_interval_widths(n,sd,raw,sd_precision):
    """Independent groups; SD rounding and ordinary pooled/Welch t. Welch df is in [min n − 1, total n − 2]."""
    a,b=n
    x,y=map(float,sd)
    h=10**(-sd_precision)/2
    zlo,zhi=tcrit(a+b-2),tcrit(min(a,b)-1)
    ds=(x-h,y-h),(x+h,y+h)
    pool=lambda s: sqrt(((a-1)*s[0]**2+(b-1)*s[1]**2)/(a+b-2)*(1/a+1/b))
    welch=lambda s: sqrt(s[0]**2/a+s[1]**2/b)
    hw=(float(f(raw[2])-f(raw[1]))/2-.005,float(f(raw[2])-f(raw[1]))/2+.005)
    # Using halfwidth is valid after the interval has passed symmetry check.
    ecenter=tuple(map(float,i2(raw[0])))
    z={}
    for name,factor in [("pooled",(zlo,zlo,pool)),("Welch_conservative",(zlo,zhi,welch))]:
        wmin,wmax=(factor[0]*factor[2](ds[0]),factor[1]*factor[2](ds[1]))
        z[name]={"halfwidth":pair([wmin,wmax]),
                 "lower":pair([ecenter[0]-wmax,ecenter[1]-wmin]),
                 "upper":pair([ecenter[0]+wmin,ecenter[1]+wmax]),
                 "as_printed_halfwidth_compatible":intersect((wmin,wmax),hw)}
    return z

def exact_p(n,k):
    n0,n1=n; a,b=k; s=a+b
    observed=comb(n0,a)*comb(n1,b)
    ws=[comb(n0,k0)*comb(n1,s-k0) for k0 in range(max(0,s-n1),min(n0,s)+1)]
    return Q(sum(w for w in ws if w<=observed), comb(n0+n1,s))

c=d["cohort"]; n=c["analysis_population"]
assert c["registry_two_arm_raw_randomizations"]-sum(c["two_arm_postrandom_exclusions"].values())==sum(n)==204
assert c["cn_bulletin_completed_collection"]==n
assert all(
    x<=y<=z for x,y,z in zip(c["table2_cmai_6w"],c["figure1_followed_6w"],n)
)
assert all(
    x<=y<=z for x,y,z in zip(c["table2_cmai_12w"],c["figure1_followed_12w"],n)
)
a=d["primary"]["12w_CMAI_adjusted_difference_CI_p"]
raw=d["primary"]["12w_CMAI_raw_difference_CI"]
m=d["primary"]["12w_CMAI_raw_group_means_and_SD"]
m_minus_p=m[0][0]-m[1][0]
assert m_minus_p>0 and raw[0]>0 and abs(raw[0]-m_minus_p)<=.10
out={"cohorts":{
    "short_trial_analysis_n":sum(n),"three_arms_hta_n":sum(n)+c["carbamazepine_in_hta_report"],
    "bulletin_minus_CMAI_observed_6w":diff(c["cn_bulletin_completed_collection"],c["table2_cmai_6w"]),
    "bulletin_minus_CMAI_observed_12w":diff(c["cn_bulletin_completed_collection"],c["table2_cmai_12w"]),
    "CMAI_primary_observed_n":sum(c["table2_cmai_12w"]),
    "CMAI_primary_observed_percent_by_arm":risk(c["table2_cmai_12w"],n),
    "anyfollowup_minus_CMAI_12w":diff(c["figure1_followed_12w"],c["table2_cmai_12w"])},
    "HTA_abstract_order":{
     "table_mirtazapine_minus_placebo":a[:3],
     "equivalent_placebo_minus_mirtazapine":[-a[0],-a[2],-a[1]],
     "sign_of_raw_score_difference_verifies_table_order":raw[0]>0,
     "p_value":a[3],
     "CI_contains_plan_relevant_favourable_difference":a[1] <= -d["primary"]["plan_relevant_difference"] <= a[2]},
    "carer_CI_checks":{},"safety":{}}

for name,(week,ns,mean,sd,rci,aci,ap) in d["carer_table_lancet"].items():
    hta_ci=rci.copy()
    hta_ci[1]=d["carer_table_hta_changed_raw_interval_lower_only"].get(name,rci[1])
    z={"lancet_raw_symmetry":sym(rci),"hta_raw_symmetry":sym(hta_ci),"both_adjusted_symmetry":sym(aci),
       "ordinary_independent_t_vs_raw_CI":difference_interval_widths(ns,sd,rci,2 if name.startswith("EQ5D") else 1)}
    out["carer_CI_checks"][name]=z

O=out["carer_CI_checks"]
assert [k for k,x in O.items() if not x["lancet_raw_symmetry"]["rounding_feasible"]]==["Zarit_6w"]
assert [k for k,x in O.items() if not x["hta_raw_symmetry"]["rounding_feasible"]]==["Zarit_6w"]
assert all(x["both_adjusted_symmetry"]["rounding_feasible"] for x in O.values())
assert [k for k,x in O.items() if not x["ordinary_independent_t_vs_raw_CI"]["pooled"]["as_printed_halfwidth_compatible"]]==["Zarit_6w","NPI_distress_6w"]
sc=sym(d["Zarit_6w_adjusted_prose_both_works"][:3])
assert not sc["rounding_feasible"]
out["Zarit_6w_adjusted_prose_CI_check"]=sc

s=d["safety"]
out["safety"]["16w_nominal_n_death_risks"]=risk(s["16w_deaths"],n)
out["safety"]["16w_Fisher_two_sided"]=rd(exact_p(n,s["16w_deaths"]))
out["safety"]["16w_death_risk_difference_pp"]=rd(100*Q(s["16w_deaths"][0]-s["16w_deaths"][1],n[0]))
assert round(out["safety"]["16w_Fisher_two_sided"],3)==.065
for w in (26,52):
    key=f"{w}w"; deaths=s[key+"_deaths"]; alive=s[key+"_alive"]; missing=s[key+"_unknown"]
    known=plus(deaths,alive); assert plus(known,missing)==n
    low=[Q(a,b) for a,b in zip(deaths,n)]
    high=[Q(a+c,b) for a,b,c in zip(deaths,n,missing)]
    out["safety"][key]={"known_status_n":known,"known_status_death_pct":risk(deaths,known),
        "known_status_Fisher_descriptive_only":rd(exact_p(known,deaths)),
        "randomized_denom_worst_case_diff_pp":pair([100*(low[0]-high[1]),100*(high[0]-low[1])])}

out["provenance_labels"]=d["provenance_labels"]
print(json.dumps(out,indent=2,ensure_ascii=False,sort_keys=True))
