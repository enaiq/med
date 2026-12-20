#!/usr/bin/env python3
"""Reproduce public aggregate checks without network or individual data."""
from fractions import Fraction
from pathlib import Path
from math import sqrt, log, erfc, comb
import json

S=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
g,l,d,s=(S[x] for x in ("ge","liu","dcruz","send"))

def f(x): return Fraction(str(x))
def round_ok(num,n,t,places=1):
    target=f(t); half=Fraction(1,2*10**places)
    return target-half<=Fraction(100*num,n)<target+half

def numerators(t,ns):
    return [[k,n] for n in ns for k in range(n+1) if round_ok(k,n,t)]

def pearson(a,n,b,m):
    N=n+m
    return erfc(sqrt(N*(a*m-b*n)**2/(n*m*(a+b)*(N-a-b))/2))
def fisher(a,n,b,m):
    total=a+b; N=n+m
    masses=[comb(n,k)*comb(m,total-k) for k in range(max(0,total-m),min(n,total)+1)]
    target=comb(n,a)*comb(m,b)
    return float(Fraction(sum(x for x in masses if x<=target),comb(N,total)))

deaths=[sum(g[key][k] for k in g["death_rows"]) for key in ["table2_rows_end","table2_rows_nof"]]
survivors=[n-k for n,k in zip(g["n"],deaths)]
assert survivors==[53,27]
normal_strata=("overall","pT1","pT2","doi_le5","doi_gt5")
nkeys={"overall":"n","pT1":"stage_t1","pT2":"stage_t2","well":"histology_well","other":"histology_other","doi_le5":"doi_le5","doi_gt5":"doi_gt5"}
normal={k:[numerators(p,[n]) for p,n in zip(g["table3_rates"][k],g[nkeys[k]])] for k in normal_strata}
assert all(len(x)==1 for v in normal.values() for x in v)
assert [normal["pT1"][i][0][0]+normal["pT2"][i][0][0] for i in range(2)]==survivors
assert [normal["doi_le5"][i][0][0]+normal["doi_gt5"][i][0][0] for i in range(2)]==survivors
nwell=g["histology_well"][1]; not_event=100*Fraction(nwell-1,nwell)
assert not_event < f("94.95") < 100
g_print=[g["table3_rates"][x][1] for x in ["well","other"]]
direct=[numerators(p,[n]) for p,n in zip(g_print,[19,20])]
fixed=[numerators(p,[n]) for p,n in zip(g_print,[20,19])]
assert direct==[[],[]] and fixed==[[[19,20]],[[8,19]]]
neck_total=sum(g["neck_group_event"])
grade_hits=[]
for m in range(1,sum(g["n"])):
    n=sum(g["n"])-m
    for k in range(min(m,neck_total)+1):
        j=neck_total-k
        if j<=n and round_ok(k,m,7.1) and round_ok(j,n,31.8):
            grade_hits.append([k,m,j,n])
assert grade_hits==[[4,56,14,44]]
assert grade_hits[0][1]==g["histology_well"][0]+g["histology_other"][1]
assert grade_hits[0][3]==g["histology_other"][0]+g["histology_well"][1]
assert [numerators(x,[n]) for x,n in zip(g["neck_stage_percent_t1_t2"],[49,51])]==[[[5,49]],[[13,51]]]
geo={k:[sqrt(lo*hi),h*h/hi,h*h/lo] for k,(h,lo,hi) in l["buccal_cox"].items()}
def wald_possible(h,lo,hi,e=.0005):
    cent=(sqrt((lo-e)*(hi-e)),sqrt((lo+e)*(hi+e)))
    pt=(h-e,h+e)
    return {"allowed_mid_hr":cent,"allowed_point_hr":pt,"overlap":max(cent[0],pt[0])<=min(cent[1],pt[1])}
gmid={k:wald_possible(*v) for k,v in l["buccal_cox"].items()}
assert {k:v["overlap"] for k,v in gmid.items()}=={"OS":True,"DSS":False,"RFS":True}
local={}
for k in ["local_recurrence","regional_recurrence","occult"]:
    a,b=l[k];n,m=l["n"]
    local[k]=[pearson(a,n,b,m),fisher(a,n,b,m)]
assert all(abs(local[k][0]-actual)<=.0005 for k,actual in zip(["local_recurrence","regional_recurrence","occult"],l["locreg_print_p"]))
def send_nodes(values):
    hits=[]
    for n1 in range(1,s["clinical_assign_end"][0]+1):
        n2=s["eligible_assigned_end_received_end"][1]-n1
        if not 0<n2<=s["clinical_assign_end"][1]:continue
        for k1 in range(n1+1):
            k2=s["eligible_assigned_end_received_end"][0]-k1
            if 0<=k2<=n2 and round_ok(k1,n1,values[0]) and round_ok(k2,n2,values[1]):hits.append([k1,n1,k2,n2])
    return hits
assert send_nodes(s["abstract_ct_percent"])==[]
assert send_nodes(s["results_ct_percent"])==[[13,68,16,46]]

results={
 "ge":{
  "body_table2_death_category_total":deaths,"overall_alive_reconstruction":survivors,
  "table3_empirical_positive_controls":normal,
  "all_cohort_grade_neck_unique_event_fraction":grade_hits,
  "neck_group_pearson_p":pearson(6,61,12,39),"neck_group_fisher_p":fisher(6,61,12,39),
  "neck_group_p_from_printed_chisq":erfc(sqrt(g["neck_group_chisq_p"][0]/2)),
  "neck_group_printed_chisq_and_p":g["neck_group_chisq_p"],
  "nof_well_observed_subgroup_n":nwell,"km_max_if_any_death_percent":float(not_event),
  "km_if_no_death_percent":100,"printed_well_95_percent_rounding_lower":94.95,
  "nof_well_other_direct_exact_numerators":direct,"nof_well_other_swapped_denominator_numerators":fixed,
  "chi_squared_1df_table_positive_checks":[{"printed_p":p,"from_printed_chisq":erfc(sqrt(x/2))} for x,p in g["table3_chisq_p"]]
 },
 "liu":{
  "rfs_rrfs_end_minus_obs_pp":[float(f(a)-f(b)) for a,b in l["positive_rfs_rrfs"]],
  "buccal_cox_multiplicative_midpoints_and_one_endpoint_fingerprints":geo,"buccal_cox_rounding_bounds":gmid,
  "table4_cross_checks_pearson_fisher":local,
  "cited_enrollment_vs_random_enrollment":[l["dc_print_enrolled"],d["random_all"]]
 },
 "dcruz":{
  "screened_planned_random_report_observed":[d["screened"],d["planned"],d["random_all"],sum(d["report_arms"]),sum(d["loss_followup_denom"])],
  "lost_percent_observed_denominators":[100*k/n for k,n in zip(d["followup_lost"],d["loss_followup_denom"])],
  "event_totals":[sum(d["recurrence"]),sum(d["death"])],
  "three_year_os_dfs_absolute_pp":[float(f(v[0])-f(v[1])) for v in [d["os3_rates"],d["dfs3_rates"]]],
  "ascomortality_hr_ci":d["ascomort"],"nejmmortality_hr_ci":d["nejmmort"],
 },
 "send":{
  "flow_actual_random_and_analyzed":[s["random_assigned"],s["random_assigned"]-s["excluded"],sum(s["analysis"]),s["observational"]],
  "abstract_exact_solutions":send_nodes(s["abstract_ct_percent"]),"results_exact_solutions":send_nodes(s["results_ct_percent"]),
  "results_inferred_numeric_percent":[100*13/68,100*16/46],"table2_distinct_dfs_estimands":[s["fiveyear_dfs_itt_risk_diff"],s["fiveyear_dfs_itt_hr"]],
  "published_correction_fakih_relative_risk":[float(Fraction(a*b,c*d)) for a,c,d,b in [s["overall_fakih_before"],s["overall_fakih_after"]]]
 }
}
print(json.dumps(results,ensure_ascii=False,indent=2,sort_keys=True))
