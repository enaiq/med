#!/usr/bin/env python3
"""Offline arithmetic for published aggregate DCIS counts and intervals."""
import json
import math as m
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist

D=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
N=D["niu"]
B=D["b35"]
I=D["ibis"]
Z=NormalDist().inv_cdf(.975)
def R(x): return round(x,9)
def pct(k,n): return 100*F(k,n)
def rounded_hits(n, target):
    d=len(target.partition(".")[2]); x=F(target); h=F(1,2*10**d)
    return [k for k in range(n+1) if x-h<=pct(k,n)<x+h]
def se_for(lo,hi): return m.log(hi/lo)/(2*Z)
def half2(item):
    v=F(item); h=F(1,200)
    return float(v-h),float(v+h)
def pnorm(z): return m.erfc(abs(z)/m.sqrt(2))
def chi2(a,b,n1,n0):
    c,d=n1-a,n0-b
    chi=(n1+n0)*(a*d-b*c)**2/(n1*n0*(a+b)*(c+d))
    return chi,pnorm(m.sqrt(chi))
def fisher(a,b,n1,n0):
    e=a+b; n=n1+n0
    den=m.comb(n,e)
    weights=[m.comb(n1,k)*m.comb(n0,e-k) for k in range(max(0,e-n0),min(n1,e)+1)]
    p0=m.comb(n1,a)*m.comb(n0,b)
    return F(sum(w for w in weights if w<=p0),den)
a,b=N["analyzed"]
assert a+b==N["screened"]-N["excluded"]==1007
baselines={}
for key,x,y,p in N["baseline_rows"]:
    c,chp=chi2(x,y,a,b)
    baselines[key]=[R(c),R(chp),f"{chp:.3f}"==p]
assert all(v[-1] for v in baselines.values())
ae=[rounded_hits(n,s) for n,s in zip(N["analyzed"],N["any_adverse_pct"])]
assert ae==[[293],[33]]
check={}
for key,et,nt,hr,l,u,p in N["table3_rows"]:
    E=et+nt
    bare=se_for(float(l),float(u))
    lo1,lo2=half2(l);hi1,hi2=half2(u);h1,h2=half2(hr)
    widest=se_for(lo1,hi2);narrowest=se_for(lo2,hi1)
    cox_min=m.sqrt(E/(et*nt)) if et*nt else None
    vmin,vmax=1/widest**2,1/narrowest**2
    candidates=[et-m.log(h)*v for h in (h1,h2) for v in (vmin,vmax)]
    Elo,Ehi=max(0,min(candidates)),min(E,max(candidates))
    # For log-rank, tied failures only lower the variance at given q.
    # E is expected ET events under the null for a one-step Peto formulation.
    ep=min(max(E/2,Elo),Ehi)
    vupper=ep*(E-ep)/E if Elo<=Ehi else 0.0
    check[key]={"events":E,"printed_width_implied_se":R(bare),"se_max_under_rounding":R(widest),
      "cox_model_information_se_min":R(cox_min) if cox_min else None,
      "cox_width_disjoint":None if cox_min is None else cox_min>widest,
      "peto_min_information":R(vmin),"peto_max_information_given_event_and_log_hr_ranges":R(vupper),
      "peto_width_disjoint_under_joint_method":vmin>vupper,
      "central_log_wald_p":R(pnorm(m.log(float(hr))/bare))}
unamb={"er_1_to_10","ki67_lt15"}
assert unamb <= {k for k,v in check.items() if v["peto_width_disjoint_under_joint_method"]}
assert {"all","age_le50","size_gt20","ki67_lt15"} <= {k for k,v in check.items() if v["cox_width_disjoint"]}
coarse={k:R(m.exp(nt0/et0)) for k,et0,nt0 in N["subtotal_at_zero_benchmark"]}
assert all(abs(coarse[k]-float(hr))<.08 for k,et,nt,hr,l,u,p in N["table3_rows"] if k in coarse)
resp=N["bilateral_reply"]
assert resp["n"]==N["bilateral_final_table"]["n"] and resp["events"]!=N["bilateral_final_table"]["events"]
reply_lo=half2(resp["lo"])[0]
reply_hi=half2(resp["hi"])[1]
reply_hr=half2(resp["hr"])[1]
widest=se_for(reply_lo,reply_hi)
waldmax=pnorm(abs(m.log(reply_hr))/widest)
need=m.ceil(4/widest**2)
assert need==35763 and waldmax<.017 and float(resp["p"])>.53
assert widest<2/m.sqrt(N["screened"])
assert B["qol_enrolled"]>B["qol_baseline"]>sum(B["qol_analyzed"])
assert [x+y for x,y in zip(B["invasive"],B["dcis"])]==B["events"]
assert sum(I["randomized"])-sum(I["analyzed"])==42
assert sum(B["randomized"])+sum(I["randomized"])==6084
assert sum(B["disease_followup"])+sum(I["analyzed"])==6015
assert I["radiotherapy"]<sum(I["analyzed"])
n_h=D["chinese_hospital_report_count"]
res={"niu":{"screened":N["screened"],"analysis":a+b,"exclusions":N["excluded"],
       "pearson_controls":baselines,"adverse_count":ae,
       "overall_recurrence_fisher_p":R(float(fisher(*N["events"],a,b))),
       "approximate_fixed_risk_set_zero_event_peto_hr":coarse,
       "table3_condition_checks":check,
       "bilateral_author_response":{"reported_reply_events":resp["events"],"final_table_events":N["bilateral_final_table"]["events"],
           "rounding_compatible_max_se":R(widest),"same_two_sided_log_wald_p_upper":R(waldmax),
           "minimum_events_for_binary_cox_or_unweighted_peto":need,
           "minimum_se_if_all_screened_were_events":R(2/m.sqrt(N["screened"])),
           "minimum_se_with_extra_event_allowed":R(2/m.sqrt(sum(N["events"])+1))}},
       "randomized_chain":{"formal_randomized_sum":6084,"disease_or_primary_analysis_sum":6015,"difference_from_chinese_report":[6084-n_h,6015-n_h],
         "ibis_radiotherapy_pct":R(float(pct(I["radiotherapy"],sum(I["analyzed"])))),
         "ibis_primary_events":sum(I["recurrence"]),"ibis_postrandomization_exclusions":42,
         "b35_qol_analyzed":sum(B["qol_analyzed"]),
         "b35_qol_analyzed_pct_of_randomized":R(float(pct(sum(B["qol_analyzed"]),sum(B["randomized"])))),
         "b35_grade_quoted_pct_using_qol_denominator":[R(float(pct(k,n))) for k,n in zip(N["grade_b35_in_reply"],B["qol_analyzed"])],
         "b35_events_partition_matches":[x+y for x,y in zip(B["invasive"],B["dcis"])]},
       "existing_b24_transmission":{"nci_p_over_published_lancet_p":R(float(F(D["b24"]["nci_pdq_print_p"])/F(D["b24"]["primary_print_p"])))}
}
print(json.dumps(res,ensure_ascii=False,indent=2,sort_keys=True))
