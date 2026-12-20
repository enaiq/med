#!/usr/bin/env python3
"""ADMET2 published aggregates: integer percentage feasibility, endpoint and count checks."""
from fractions import Fraction as Q
from math import comb, erfc, exp, log, sqrt
import json
from pathlib import Path

d=json.loads(Path(__file__).with_name("inputs.json").read_text())
def q(x): return Q(str(x))
def rd(x): return round(float(x),9)
def props(x,n): return [rd(Q(100*k,v)) for k,v in zip(x,n)]

def pct_feasible(k,p,ndigits,nmax):
    h=Q(1,2*10**ndigits)
    p=q(p)
    possible=[n for n in range(k,nmax+1) if p-h<=Q(100*k,n)<=p+h]
    nearest=min(range(k,nmax+1),key=lambda n:abs(Q(100*k,n)-p))
    return {"candidate_denominators":possible,
            "required_real_denominator_interval":[rd(Q(100*k)/(p+h)),rd(Q(100*k)/(p-h))],
            "closest_integer_denominator":nearest,"closest_percent":rd(Q(100*k,nearest))}

def fisher_two_sided(n, k):
    s=sum(k);m=sum(n);w=comb(n[0],k[0])*comb(n[1],k[1])
    rows=[comb(n[0],i)*comb(n[1],s-i) for i in range(max(0,s-n[1]),min(s,n[0])+1)]
    return rd(Q(sum(c for c in rows if c<=w),comb(m,s)))

def solve(A,b):
    M=[list(x)+[y] for x,y in zip(A,b)]
    n=len(b)
    for i in range(n):
        k=max(range(i,n),key=lambda z:abs(M[z][i]))
        M[i],M[k]=M[k],M[i]
        a=M[i][i]
        assert abs(a)>1e-13
        M[i]=[v/a for v in M[i]]
        for k in range(n):
            if k==i: continue
            a=M[k][i]
            M[k]=[v-a*w for v,w in zip(M[k],M[i])]
    return [v[-1] for v in M]

def ordinal_raw(groups):
    """Unadjusted aggregate common cumulative OR; drop only a category empty in both arms."""
    groups=[[a[i] for i in range(len(a)) if sum(z[i] for z in groups)] for a in groups]
    P=len(groups[0])
    N=sum(map(sum,groups))
    thresholds=[]
    for j in range(P-1):
        cum=sum(sum(a[:j+1]) for a in groups)
        thresholds.append(log(cum/(N-cum)))
    t=thresholds+[0.]
    def sig(x):
        u=exp(-abs(x))
        return u/(1+u) if x<0 else 1/(1+u)
    def derivatives(t):
        if any(t[i]<=t[i-1] for i in range(1,P-1)):return -float("inf"),None,None
        g=[0.] * P
        h=[[0.]*P for _ in range(P)]
        l=0.
        for x,a in ((0,groups[1]),(1,groups[0])):
            for j,count in enumerate(a):
                if not count:continue
                v=0.
                dv=[0.] * P
                d2v=[[0.]*P for _ in range(P)]
                for k,sign in ((j,1),(j-1,-1)):
                    if k<0:continue
                    if k==P-1:
                        v+=sign
                        continue
                    s=sig(t[k]+x*t[-1])
                    a1=s*(1-s)
                    a2=a1*(1-2*s)
                    v+=sign*s
                    dv[k]+=sign*a1
                    dv[-1]+=sign*a1*x
                    d2v[k][k]+=sign*a2
                    d2v[k][-1]+=sign*a2*x
                    d2v[-1][k]+=sign*a2*x
                    d2v[-1][-1]+=sign*a2*x*x
                if v<=0: return -float("inf"),None,None
                l+=count*log(v)
                for k in range(P):
                    g[k]+=count*dv[k]/v
                    for j in range(P):
                        h[k][j]+=count*(d2v[k][j]/v-dv[k]*dv[j]/v**2)
        return l,g,h
    for _ in range(80):
        ll,g,h=derivatives(t)
        delta=solve(h,[-x for x in g])
        if max(map(abs,delta))<1e-7:break
        for j in range(40):
            z=[a+b/2**j for a,b in zip(t,delta)]
            if derivatives(z)[0]>=ll:
                t=z
                break
        else:raise AssertionError("ordinal optimizer line search")
    else:raise AssertionError("ordinal optimizer failed")
    ll,g,h=derivatives(t)
    assert max(map(abs,g))<1e-5
    col=solve([[-v for v in x] for x in h],[0.]*(P-1)+[1.])
    se=sqrt(col[-1]); b=t[-1]; z=1.959963984540054*se
    return {"model":"common cumulative logit, treatment and thresholds only, grouped likelihood",
            "used_categories":P,"OR":rd(exp(b)),"OR_CI_Wald_95":[rd(exp(b-z)),rd(exp(b+z))],
            "p_Wald_two_sided":rd(erfc(abs(b/se)/sqrt(2))),"log_likelihood":rd(ll)}

n=d["randomized"]
obs=d["table2_and_registry_6m_observed"]
counts=d["table2_CGIC_6m_categories"]
improved=[sum(row[:3]) for row in counts]
assert list(map(sum,counts))==obs
for x,pp,N in zip(counts,d["table2_CGIC_6m_percents"],obs):
 for k,p in zip(x,pp):
    assert abs(Q(k*100,N)-q(p))<=Q(1,20)
assert improved==[39,32]
assert d["CN_bulletin_groups_in_prose"]==d["author_reported_full_dose_all_visits"]["count"]
a=d["author_reported_full_dose_all_visits"];b=d["author_reported_adherence_most_days_all_visits"]
bad=[pct_feasible(x,y,a["pct_decimals"],z) for x,y,z in zip(a["count"],a["pct"],n)]
good=[pct_feasible(x,y,b["pct_decimals"],z) for x,y,z in zip(b["count"],b["pct"],n)]
assert all(not j["candidate_denominators"] for j in bad)
assert all(k in j["candidate_denominators"] for k,j in zip(d["completed_or_in_month6_ITT"],good))
lo=[Q(x,a) for x,a in zip(improved,n)]
hi=[Q(x+a-b,a) for x,a,b in zip(improved,n,obs)]
sa=d["JAMA_adverse_events_section_SAE_events_by_arm"]
assert d["JAMA_abstract_number_of_SAE_events_over_study"]==sa[0]
alpha=d["protocol_two_sided_alpha_each_primary"]
out={
 "published_groups":{"randomized":n,"study_completion":d["completed_or_in_month6_ITT"],"6m_efficacy_table":obs,
    "CN_description_minus_randomized":[x-y for x,y in zip(d["CN_bulletin_groups_in_prose"],n)]},
 "adherence_numerator_denominator_checks":{"full_dose_typical_integer_count":bad,"positive_control_same_paragraph":good,
    "full_dose_pct_if_randomized_denom":props(a["count"],n),
    "full_dose_pct_if_completer_denom":props(a["count"],d["completed_or_in_month6_ITT"])},
 "6_month_CGIC":{
     "binary_improved":improved,"binary_improved_pct":props(improved,obs),
     "binary_unadjusted_OR":rd(Q(improved[0]*(obs[1]-improved[1]),(obs[0]-improved[0])*improved[1])),
     "binary_Fisher_2s":fisher_two_sided(obs,improved),
     "published_proportional_odds_model":d["table2_CGIC_proportional_odds_primary_OR_ci_p"],
     "conditional_unadjusted_aggregate_proportional_odds_model":ordinal_raw(counts),
     "full_randomized_population_crude_binary_risk_difference_worst_case_PP":[rd(100*(lo[0]-hi[1])),rd(100*(hi[0]-lo[1]))]},
 "coprimary_alpha":alpha,
 "coprimary_passing_0_025":{"NPI":d["table2_NPI_APATHY_adjusted_primary_effect_ci_p"][-1]<alpha,
     "CGIC":d["table2_CGIC_proportional_odds_primary_OR_ci_p"][-1]<alpha},
 "adverse_event_count_units":{
  "main_abstract_event_count":d["JAMA_abstract_number_of_SAE_events_over_study"],
  "main_body_event_total":sum(sa),"difference":sum(sa)-d["JAMA_abstract_number_of_SAE_events_over_study"],
  "registry_serious_AE_people":d["CTgov_2023_SAE_people_by_arm"],
  "registry_serious_AE_affected_pct":props(d["CTgov_2023_SAE_people_by_arm"],n),
  "registry_other_AE_affected_pct":props(d["CTgov_2023_other_AE_people_by_arm"],n),
  "registry_event_mentions":d["CTgov_2023_SAE_posted_event_mentions_by_arm"],
  "registry_event_term_rows":d["CTgov_2023_number_of_SAE_event_terms"]}}
assert out["6_month_CGIC"]["conditional_unadjusted_aggregate_proportional_odds_model"]["OR"] != d["table2_CGIC_proportional_odds_primary_OR_ci_p"][0]
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
