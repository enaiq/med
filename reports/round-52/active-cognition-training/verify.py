#!/usr/bin/env python3
"""Reproduce the reported public aggregate checks; no individual data."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

p=Path(__file__).parent
x=json.loads((p/'inputs.json').read_text())
def pct(a,b):
    return 100*a/b
def rounded(a,b,step="0.1"):
    return (Decimal(100)*Decimal(a)/b).quantize(Decimal(step),rounding=ROUND_HALF_UP)
def diff(a,b):
    return [round(i-j,8) for i,j in zip(a,b)]
D={}
t=x["r14_T2_10y_99pct_CI"]
D["2014_intervals_exclude_zero"]={name:[lo>0 or hi<0 for _,lo,hi in rows] for name,rows in t.items()}
D["2014_table_minus_body_IADL_pct_points"]=diff(x["r14_T2_IADL_at_or_above_baseline_percent"]["table"],x["r14_T2_IADL_at_or_above_baseline_percent"]["body"])
a,b=x["ed17_T1_arm_n"],x["ed17_T2_column_n"]
assert sum(a)==sum(b)==2785
m={name:[sum(t1),sum(t2),sum(t1)-sum(t2)] for name,(t1,t2) in x["ed17_T1_T2_baseline_counts"].items()}
assert [k for k,v in m.items() if v[-1]]==["women"],m
D["2017_T1_sum_T2_sum_and_difference"]=m
D["2017_T2_women"]={
    "printed_1885_over_2525_percent":pct(1885,b[0]),
    "coherent_candidate_2123_minus_183":sum(x["ed17_T1_T2_baseline_counts"]["women"][0])-183,
    "candidate_1940_over_2525_percent":pct(1940,b[0]),
    "denominators_for_1885_given_printed_percent":
    [n for n in range(1885,b[0]+1) if str(rounded(1885,n))==x["ed17_T2_women_pct_no_dementia_print"]]}
assert D["2017_T2_women"]["denominators_for_1885_given_printed_percent"]==[2453,2454,2455,2456]
D["2017_T1_control_lost_13_over_695_pct"]=pct(x["ed17_T1_control_lost"][0],a[0])
u=x["ed17_S2_union_sizes"]
A,B,C=u['A'],u['B'],u['C']
AB=A+B-u["A_or_B"]; AC=A+C-u["A_or_C"]; BC=B+C-u["B_or_C"]
ABC=u["A_or_B_or_C"]-A-B-C+AB+AC+BC
v={"A_only":A-AB-AC+ABC,"B_only":B-AB-BC+ABC,"C_only":C-AC-BC+ABC,
   "AB_only":AB-ABC,"AC_only":AC-ABC,"BC_only":BC-ABC,"ABC":ABC}
assert tuple(v.values())==(32,73,112,13,5,21,4) and sum(v.values())==260
D["2017_three_criteria"]={"disjoint_counts":v,"C_report_any_percent":pct(C,260),
 "A_or_B_only_no_C_percent":pct(260-C,260),"two_criteria_pct":pct(AB+AC+BC-3*ABC,260),
 "three_criteria_pct":pct(ABC,260)}
event=x["ed17_T3_events_control_memory_reasoning_speed"]
s=x["ed17_S1_speed_n_sessions_0to7_8plus_noB_8plus_le4B_8plus_5to8B"]
se=x["ed17_S1_speed_events_same_order"]
assert sum(event)==b[-1] and sum(s)==a[-1] and sum(se)==event[-1]
D["2017_speed"]={"S1_n_atleast8":sum(s[1:]),"S1_cases_atleast8":sum(se[1:]),
 "S3_n_cases_same_label":x["ed17_S3_eligibles_N_cases"],"body_n_atleast8":x["ed17_body_eligibles"],
 "T3_speed_without_composite_event":a[-1]-event[-1],"S1_booster_sessions_n":sum(s[2:]),
 "S1_booster_sessions_cases":sum(se[2:]),"crude_fraction_relative_reduction_pct":100*(1-(event[-1]/a[-1])/(event[0]/a[0]))}
starts,*removed=x["co26_flow_initial_nonlinked_advantage_died_prevalent"]
flow=[starts]
for i in removed:
    flow.append(flow[-1]-i)
aa=x["co26_T2_N_ineligible_B_assign_B_noassign"];ee=x["co26_T2_cases_ineligible_B_assign_B_noassign"]
assert sum(i[0] for i in aa)==flow[-1]==2021 and sum(i[0] for i in ee)==916
for N,ev in zip(aa[1:],ee[1:]):
    assert N[0]==sum(N[1:]) and ev[0]==sum(ev[1:]) and all(c<=n for c,n in zip(ev,N))
m=[sum(n[2:]) for n in aa[1:]]
assert m==[465,456,449] and sum(m)==1370
assert x["co26_methods_eligible_speed_memory_reasoning"]==list(reversed(m))
D["2026_flow"]={"successive_counts":flow,"first_assignment_n":flow[-1],"second_assignment_eligible_n":sum(m),
 "second_assignment_ineligible_n":sum(n[1] for n in aa[1:]),"eligible_by_speed_memory_reasoning":m,
 "T2_minus_methods":diff(m,x["co26_methods_eligible_speed_memory_reasoning"])}
def comparison(a,n,b,m):
    return {"case_over_n":[[a,n],[b,m]],"risk_unadjusted_pct":[pct(a,n),pct(b,m)],
     "absolute_crude_difference_pp":pct(b,m)-pct(a,n),"relative_crude_reduction_pct":100*(1-(a/n)/(b/m))}
D["2026_observed_fractions_not_time_to_event_estimates"]={
 "speed_boost_assignment_vs_control":comparison(ee[1][2],aa[1][2],ee[0][0],aa[0][0]),
 "within_eligible_speed_second_assignment":comparison(ee[1][2],aa[1][2],ee[1][3],aa[1][3]),
 "whole_speed_arm_vs_control":comparison(ee[1][0],aa[1][0],ee[0][0],aa[0][0])}
raw=x["co26_embedded_xlsx"][0]["rows"]
def hrround(v):
    return [float(Decimal(str(i)).quantize(Decimal("0.01"),rounding=ROUND_HALF_UP)) for i in v]
hr={k:hrround(v) for k,v in raw.items()}
assert [hr[z] for z in ["E5:G5","H9:J9","L9:N9","T9:V9"]]==[x["co26_T2_HR_speed_whole_adjusted"],x["co26_T2_HR_speed_booster_unadjusted"],x["co26_T2_HR_speed_booster_adjusted"],x["co26_T2_HR_speed_booster_within"]]
assert x["co26_3_3_HR_print_label_adjusted"]==hr["H9:J9"] and hr["H9:J9"]!=hr["L9:N9"]
D["2026_report_label_and_workbooks"]={"Cox_rounded":hr,"Fine_Gray_rounded":{k:hrround(v) for k,v in x["co26_embedded_xlsx"][1]["rows"].items()},
 "within_speed_cox_unrounded_upper":raw["T9:V9"][-1],
 "adjusted_hazard_reduction_vs_no_contact_percent":100*(1-hr["L9:N9"][0])}
print(json.dumps(D,ensure_ascii=False,indent=2))
