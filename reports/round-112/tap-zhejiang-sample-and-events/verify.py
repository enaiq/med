#!/usr/bin/env python3
"""R112 public aggregate calculations; no trial records are used."""
from datetime import date
from decimal import Decimal as D, ROUND_CEILING, ROUND_HALF_UP
from fractions import Fraction as Q
from math import exp,lgamma,log,log1p
from pathlib import Path
import json

r=json.loads(Path(__file__).with_name("inputs.json").read_text())
z=r["zhejiang2026"];g=r["gitlin2021"]
n=z["a"]+z["b"]

def interval(t):
    v=D(t); b=D(".5").scaleb(v.as_tuple().exponent)
    return v-b,v+b

def is_compatible(x,y,t):
    a,b=interval(t)
    return x<=b and y>=a

def fmt(v,d=9):
    v=(D(v.numerator)/v.denominator if isinstance(v,Q) else D(str(v)))
    return str(v.quantize(D(1).scaleb(-d),rounding=ROUND_HALF_UP))

def percent_count_candidates(percent,n):
    lo,hi=map(Q,interval(percent)); return [i for i in range(n+1) if lo<=Q(i*100,n)<=hi]

def proportion_count_candidates(proportion,n):
    lo,hi=map(Q,interval(proportion)); return [i for i in range(n+1) if lo<=Q(i,n)<=hi]

def beta_cf(a,b,x):
    tiny=1e-300
    c=1.0; d=1-(a+b)*x/(a+1)
    d=1/(d if abs(d)>tiny else tiny)
    h=d
    for j in range(1,400):
        aa=j*(b-j)*x/((a+2*j-1)*(a+2*j))
        d=1+aa*d;d=d if abs(d)>tiny else tiny
        c=1+aa/c;c=c if abs(c)>tiny else tiny
        d=1/d;h*=d*c
        aa=-(a+j)*(a+b+j)*x/((a+2*j)*(a+2*j+1))
        d=1+aa*d;d=d if abs(d)>tiny else tiny
        c=1+aa/c;c=c if abs(c)>tiny else tiny
        d=1/d;f=d*c;h*=f
        if abs(f-1)<1e-14:return h
    raise RuntimeError("beta formula failed to converge")

def beta_reg(a,b,x):
    f=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    return f*beta_cf(a,b,x)/a if x<(a+1)/(a+b+2) else 1-f*beta_cf(b,a,1-x)/b

def p_two_sided(t,df):
    x=df/(df+t*t)
    return beta_reg(df/2,.5,x)

baseline={}
n1=z["a"];n2=z["b"]
assert n1==n2==32
for key,v in z["baseline_table2"].items():
    M,SD,mc,sc,mi,si,t,p=v
    lc,uc=interval(mc); li,ui=interval(mi)
    ls1,us1=interval(sc); ls2,us2=interval(si)
    ml=(n1*lc+n2*li)/n; mh=(n1*uc+n2*ui)/n
    dwl=max(D(0),lc-ui,li-uc)
    dwh=max(abs(lc-ui),abs(uc-li))
    pool_variance=lambda a,b,d: ((n1-1)*a*a+(n2-1)*b*b+(D(n1*n2)/n)*d*d)/(n-1)
    vp=pool_variance(D(sc),D(si),D(mi)-D(mc))
    L,H=pool_variance(ls1,ls2,dwl).sqrt(),pool_variance(us1,us2,dwh).sqrt()
    sc2,si2=D(sc)**2,D(si)**2
    t_from_print=(D(mi)-D(mc))/((sc2+si2)/n1).sqrt()
    tl,th=interval(str(abs(D(t))))
    p_lo,p_hi=p_two_sided(float(th),n-2),p_two_sided(float(tl),n-2)
    wp=(sc2+si2)**2/(sc2**2/(n1-1)+si2**2/(n2-1))
    baseline[key]={
      "pooled_sample_SD":fmt(vp.sqrt()),"possible_pooled_SD_conservative_closed_band":[fmt(L),fmt(H)],
      "total_SD_printed":SD,"total_SD_in_published_rounding_band":is_compatible(L,H,SD),
      "total_mean_in_published_rounding_band":is_compatible(ml,mh,M),
      "absolute_t_from_2_group_printed_means_sd":fmt(abs(t_from_print)),
      "p_2tail_df62_for_printed_t":fmt(p_two_sided(abs(float(t)),n-2)),
      "p_2tail_df62_including_t_printing_band":[fmt(p_lo),fmt(p_hi)],
      "p_in_published_rounding_band":is_compatible(D(str(p_lo)),D(str(p_hi)),p),
      "Welch_df_from_printed_group_SDs":fmt(wp),
      "p_from_printed_t_welch_df_check":fmt(p_two_sided(abs(float(t)),float(wp)))
    }
assert [k for k,d in baseline.items() if not d["total_SD_in_published_rounding_band"]]==["NPI"]
assert [k for k,d in baseline.items() if not d["p_in_published_rounding_band"]]==["NPI"]

w=z["power"]
f=lambda v,e:2*(D(w["z_alpha"])+D(w["z_beta"]))**2*v/e**2
active,control=w["pilot_active"],w["pilot_control"]
d=D(control[0])-D(active[0])
al,ah=interval(active[0]); cl,ch=interval(control[0])
dl,dh=cl-ah,ch-al
sa,sb=D(active[1]),D(control[1])
va1,va2=interval(active[1]);vb1,vb2=interval(control[1])
variance=(sa*sa+sb*sb)/2
at=f(variance,d)
nmin=f((va1**2+vb1**2)/2,dh); nmax=f((va2**2+vb2**2)/2,dl)
std_for_29=(D(w["published_before_attrition"])*d*d/(2*(D(w["z_alpha"])+D(w["z_beta"]))**2)).sqrt()
power_results={"effect_difference":fmt(d,2),"pooled_pilot_SD":fmt(variance.sqrt()),"unrounded_n_per_group":fmt(at),
"pooled_unrounded_n_per_group_with_print_rounding":[fmt(nmin),fmt(nmax)],"unrounded_lower_using_favourable_smaller_SD_and_rounding":fmt(f(va1**2,dh)),
"implied_SD_for_n29_with_printed_difference":fmt(std_for_29),
"n_per_group_ceiling_from_point_formula":int(at.to_integral_value(rounding=ROUND_CEILING))}
assert f(va1**2,dh)>57

rr=z["registered"];pa=z["reported_online"];flow=z["flow"];cr=z["caregiver_work_experience"]
reg_date=date.fromisoformat(rr["registration"])
reference_end=date.fromisoformat(pa["recruitment_last_month"]+"-31")
registered_enrol_last=date.fromisoformat(rr["recruit_planned_end"])
years_below=cr["reported_below_1_year"]
assert years_below["active"]+years_below["control"]==years_below["all"]
assert cr["one_or_more_years"]["all"]+years_below["all"]==n
assert flow["initially_considered"]-flow["excluded_ineligible"]-flow["declined"]==n

ni1,nc1=g["TAP_n"],g["control_n"];N=ni1+nc1
assert N==g["total_n"]
from_count=lambda d:Q(d["control"]-d["TAP"],d["control"])*100
ev,st=g["patient_events"],g["patients_with_ge1"]
target=fmt(from_count(ev),1)
assert target==g["prose_raw_composite_patient_percent_reduction"]
co=g["caregiver_combined_symptom_or_item_within_6months"]
six=100*Q(co["TAP"]+co["control"],N)
cmp_d={}
for k,nn in (("TAP",ni1),("control",nc1)):
    v=g["caregiver_baseline_PHQ9_ge15_reported_percent"][k]
    cmp_d[k]={"denominator_if_randomized_arm_n":nn,"published_percent":v,
              "any_integer_as_percent_at_randomized_n":percent_count_candidates(v,nn),
              "candidate_counts_if_printed_value_was_a_fraction_at_randomized_n":proportion_count_candidates(v,nn)}
assert all(e["any_integer_as_percent_at_randomized_n"]==[] for e in cmp_d.values())
print(json.dumps({
 "zhejiang_independent_baseline":baseline,"zhejiang_sample_calculation":power_results,
 "zhejiang_confirmed_registered_target_total":sum(rr["arm_targets"]),
 "zhejiang_observed_total_n":n,
 "zhejiang_observed_minus_registry_n":n-sum(rr["arm_targets"]),
 "registry_and_publication_ethical_date_difference_days":(date.fromisoformat(rr["ethics"])-date.fromisoformat(pa["ethics"])).days,
 "date_of_registration_days_after_first_registry_enrollment":(reg_date-date.fromisoformat(rr["recruit_start"])).days,
 "date_of_registration_minimum_days_after_reported_recruitment_end_month":(reg_date-reference_end).days,
 "registry_recruit_end_days_after_latest_date_in_reported_end_month":(registered_enrol_last-reference_end).days,
 "secondary_registered_without_main_report_outcome":sorted(set(rr["secondary"])-set(pa["secondary"])),
 "separate_usa_counts":{
   "event_count_reduction_percent":fmt(from_count(ev)), "person_count_reduction_percent":fmt(from_count(st)),
   "person_relative_risk_reduction_if_full_randomized_denominators_percent":fmt(100*(1-Q(st["TAP"]*nc1,st["control"]*ni1))),
   "combined_six_month_caregiver_aggregate_n":co["TAP"]+co["control"],"caregiver_proportion_if_full_randomized_N_percent":fmt(six,2),
   "caregiver_proportion_discussion_printed_percent":co["discussion_percent"],
   "baseline_caregiver_denominator_check":cmp_d}
 },ensure_ascii=False,sort_keys=True,indent=2))
