#!/usr/bin/env python3
"""Separate trial time points and reproduce published public group aggregates."""
import json
from fractions import Fraction as F
from pathlib import Path

d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
J,E,N=(d[k] for k in ("jco","eortc","newe"))
def pc(x,n): return F(100*x,n)
def r(x): return round(float(x),10)
def pctlist(row,n): return [r(pc(x,n)) for x in row]
def int_round(x): return (x+F(1,2))//1
def denom_choices(num,shown,limit=400):
    return [n for n in range(max(1,num),limit+1) if F(shown)-F(1,2)<=pc(num,n)<F(shown)+F(1,2)]
def dec(x): return F(str(x))
def delpp(values): return dec(values[0])-dec(values[1])
assert [a+b for a,b in zip(J["alive"],J["dead"])]==J["n"]
z=[pc(numerator,n) for numerator,n in zip(J["dead"],J["n"])]
assert [round(float(x),1) for x in z]==J["abstract_death_pct"]
assert [int_round(x) for x in z]==[34,36]
assert J["table_death_pct"]==[34,38] and J["app_a3_death_pct"]==[20,36]
more_alive=denom_choices(J["alive"][1],J["table_alive_pct"][1])
more_dead=denom_choices(J["dead"][1],J["table_death_pct"][1])
assert not set(more_alive)&set(more_dead)
assert min(denom_choices(J["dead"][0],J["app_a3_death_pct"][0]))>J["n"][0]
cause_sum=[sum(x) for x in J["death_main_cause_counts"]]
nonc=[sum(x[1:]) for x in J["death_main_cause_counts"]]
assert cause_sum==[51,59] and nonc==[9,15]
assert [y-x for x,y in zip(J["dead"],cause_sum)]==[0,5]
assert [m for m,x in zip(J["death_main_cause_labels"],J["death_main_cause_counts"][1]) if x==5]==["cerebrovascular accident"]
partition=J["recurrence_component_counts"]; nrec=J["recurrence_n"]
printed=J["recurrence_component_printed_pct"]
assert list(map(sum,partition))==nrec
assert [sum(x[i] for i in (0,2,3,4)) for x in partition]==J["liver_any"]
assert [sum(x[i] for i in (1,2,3,5)) for x in partition]==J["lung_any"]
rounded_expected=[[int_round(pc(x,n)) for x in row] for row,n in zip(partition,nrec)]
printed_totals=list(map(sum,printed));expected_printed_lower=100-F(len(printed[0]),2)
assert printed_totals==[94,89] and all(x<expected_printed_lower for x in printed_totals)
errors=[[k for k,(a,b) in enumerate(zip(w,v),1) if a!=b] for w,v in zip(rounded_expected,printed)]
assert errors==[[1,2],[1,2,3]]
assert [sum(x) for x in J["first_dfs_event_counts"]]==J["first_dfs_event_total"]
assert [a+b for a,b in zip(J["baseline_synchronous"],J["baseline_metachronous"])]==J["n"]
def reconstruct(series):
    rs, cs=series
    assert rs[-1]==0 and cs[0]==0
    events=[a-b-c for a,b,c in zip(rs,rs[1:],cs[1:])]
    assert min(events)>=0 and sum(events)==rs[0]-sum(cs)
    return [sum(events),sum(cs)]
risk={k:[reconstruct(x) for x in value] for k,value in J["early_risk_and_censor"].items()}
assert [[pair[0] for pair in x] for x in risk.values()]==J["official_expected_early_event_counts"]
r01_rec=[pc(x,n) for x,n in zip(J["postsurgery_r01"],J["recurrence_n"])]
r01_op=[pc(x,n) for x,n in zip(J["postsurgery_r01"],J["postsurgery_operated"])]
erows=E["protocol_endpoint_results"]
assert [sum(n) for _,n,*xs in erows]==[364,342,303]
ep={k:{"population_total":sum(n),"point_gain_pp":r(delpp(v)),"hr":hr,"published_p":p} for k,n,v,hr,ci,p in erows}
ts=[k for k,n,v,hr,ci,p in erows if sum(n)==E["cn_man_n"]]
ps=[k for k,n,v,hr,ci,p in erows if v==E["cn_man_3yr_pfs_pct"]]
hs=[k for k,n,v,hr,ci,p in erows if hr==E["cn_man_pfs_hr"]]
assert (ts,ps,hs)==(["randomized"],["eligible"],["resected"])
assert [a+b for a,b in zip(E["synchronous"],E["metachronous"])]==E["arms"]
usual_gain=delpp(E["standard_pfs_sensitivity"][:2])
usual_bounds=[usual_gain-F(1,10),usual_gain+F(1,10)]
assert usual_gain==F(93,10) and dec(E["standard_pfs_printed_gain_pp"])<usual_bounds[0]
summary={
 "JCOG0603":{
  "absolute_status_rates_recomputed_pct":[pctlist([a,b],n) for a,b,n in zip(J["alive"],J["dead"],J["n"])],
  "published_62_pct_alive_denominator_candidates":more_alive,
  "published_38_pct_deaths_denominator_candidates":more_dead,
  "published_20_pct_surgery_deaths_denominator_candidates":denom_choices(J["dead"][0],J["app_a3_death_pct"][0]),
  "mutually_exclusive_main_cause_tally_assumption":cause_sum,
  "non_crc_count_under_main_cause_rows":nonc,
  "non_crc_deaths_from_total_minus_crc":[n-row[0] for n,row in zip(J["dead"],J["death_main_cause_counts"])],
  "first_recurrence_pct_exact":[pctlist(row,n) for row,n in zip(partition,nrec)],
  "first_recurrence_whole_pct_totals_printed":printed_totals,
  "first_recurrence_pct_mismatches_one_based":errors,
  "mutually_exclusive_seven_exact_pct_min_possible_rounded_sum":r(expected_printed_lower),
  "positive_controls_any_liver_any_lung_pct":[[r(pc(l,n)),r(pc(g,n))] for l,g,n in zip(J["liver_any"],J["lung_any"],nrec)],
  "timepoint_risk_reconstruction_event_and_censor_totals":risk,
  "posttrial_r01_pct_in_recurrent":list(map(r,r01_rec)),
  "posttrial_r01_pct_in_operated":list(map(r,r01_op)),
  "posttrial_r01_difference_pp_recurrent_and_operated":[r(r01_rec[0]-r01_rec[1]),r(r01_op[0]-r01_op[1])],
  "synchronous_and_metachronous_counts":[sum(J["baseline_synchronous"]),sum(J["baseline_metachronous"])],
  "distinct_os_vs_dfs_pvalues":[J["final_OS_p"],J["final_DFS_p"]]},
 "EORTC_40983":{"protocol_endpoint_results":ep,"cn_manual_roles":[ts,ps,hs],
  "baseline_synchronous_and_metachronous":[sum(E["synchronous"]),sum(E["metachronous"])],
  "usual_pfs_arithmetic_gain_pp":r(usual_gain),"usual_pfs_rounding_range_pp":list(map(r,usual_bounds)),
  "usual_pfs_gain_printed_pp":E["standard_pfs_printed_gain_pp"]},
 "New_EPOC":{"distinct_p_values":[N["pfs_interim_p"],N["pfs_final_p"],N["os_final_p"]],
  "eligible_primary_population":sum(N["n_eligible"]),"differences_in_median_months":[r(delpp(N[k])) for k in ("pfs_interim_months","pfs_final_months","os_final_months")]}
}
print(json.dumps(summary,ensure_ascii=False,sort_keys=True,indent=2))
