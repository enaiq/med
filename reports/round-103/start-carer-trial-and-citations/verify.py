#!/usr/bin/env python3
"""R103: deterministic reproduction using only published aggregate tables and margins."""
import json
from decimal import Decimal,ROUND_HALF_UP
from fractions import Fraction
from pathlib import Path
from math import comb
from itertools import product
from collections import Counter

D=json.loads(Path(__file__).with_name("inputs.json").read_text())
W=D["Wu2026"];T=D["START_trial"];A=D["implementation"]["Amador_England"]
def r(x,dp=2):
    if isinstance(x, Fraction):
        x=Decimal(x.numerator)/Decimal(x.denominator)
    y=x if isinstance(x, Decimal) else Decimal(str(x))
    return float(y.quantize(Decimal(1).scaleb(-dp), rounding=ROUND_HALF_UP))
def compact(x):
    return round(float(x),10)

row_votes=[]
for label,pimp,pund in W["p10_table6"]:
    options=[[k for k in range(W["reported_experts"]+1) if r(Fraction(k,W["reported_experts"]))==float(v)]
             for v in (pimp,pund)]
    assert all(len(a)==1 for a in options)
    row_votes.append([label,options[0][0],options[1][0]])
totals=[sum(row[i] for row in row_votes) for i in [1,2]]
n=W["reported_experts"]*len(row_votes)
ave=[Fraction(k,n) for k in totals]
minimum=min(min(x[1:]) for x in row_votes)
assert totals==[332,315] and [r(x) for x in ave]==W["p10_table6_aggregates"]
assert minimum==9 and min(float(v) for x in W["p10_table6"] for v in x[1:])==0.82
section=W["p8_table4_core_content"]
assert section["emotion_focused"]==section["meaning_focused"]
assert section["meaning_focused"]!=W["p8_table3_meaning_focused_secondary_indicators"]
fig=W["p4_figure2"]
assert fig["found"]-fig["deduplicated_out"]==fig["screened"]
assert fig["screened"]-fig["screening_exclusions"]==fig["fulltexts"]
assert fig["fulltexts"]-fig["fulltext_exclusions"]+fig["snowballed"]==fig["included"]
assert len(W["p6_to_7_table1_references_in_order"])==fig["included"]
assert W["p2_start_reference"][0] not in W["p6_to_7_table1_references_in_order"]
def percentages(value,nmax):
    return [[k,n] for n in range(1,nmax+1) for k in range(n+1) if r(100*Fraction(k,n),1)==value]
phigh=W["p4_3_1_rob_high_risk_blinding_percent"]
assert percentages(phigh,31)==[]
ppos=[W["p5_3_1_rob_low_risk_sequence_percent"],W["p5_3_1_rob_low_risk_outcome_reporting_percent"]]
pairpos=[[k for k in range(32) if r(100*Fraction(k,31),1)==q] for q in ppos]
assert pairpos==[[14],[18]]

F=T["72mo_clinical"]
point,lo,hi=F["HADS_joint_sensitivity_point_and_CI_as_printed"]
assert point>hi and F["HADS_primary_point_and_CI"][1:]==[lo,hi]
medians={k:{
    "table3_START_minus_TAU":v["median"][0]-v["median"][1],
    "body_START_minus_TAU":F["p5_results_costs_last_year_in_START_TAU_order"][k][0]-F["p5_results_costs_last_year_in_START_TAU_order"][k][1],
    "abstract_order_matches_table3":F["p1_abstract_costs_last_year"][k]==v["median"],
    "cost_available_by_group":v["n"]} for k,v in F["p6_table3_costs_last_year"].items()}
assert medians["carer"]["table3_START_minus_TAU"]==103 and medians["carer"]["body_START_minus_TAU"]==-103
assert medians["patient"]["table3_START_minus_TAU"]==medians["patient"]["body_START_minus_TAU"]
assert sum(F["randomized"])==260 and sum(F["HADS_at_any_follow_up"])==222
available=F["randomized"].copy()
hads={m:[a,b] for m,a,b in F["HADS_at_month"]}
flow=[]
for m,l1,l2 in F["figure1_losses"]:
    available=[available[0]-l1,available[1]-l2]
    actual=hads[m]
    assert all(a<=b for a,b in zip(actual,available))
    flow.append({"visit_month":m,"potential_after_listed_exits":available,"observed_HADS_total":actual,
                 "unobserved_among_remaining_count":[b-a for a,b in zip(actual,available)]})
assert flow[-1]["potential_after_listed_exits"]==[34,13]==flow[-1]["observed_HADS_total"]

def fisher2(e1,e2,n1,n2):
    m=e1+e2
    q=lambda k:comb(n1,k)*comb(n2,m-k)
    return Fraction(sum(q(i) for i in range(max(0,m-n2),min(m,n1)+1) if q(i)<=q(e1)),comb(n1+n2,m))
short=T["8mo_clinical"]
fisher=fisher2(*short["care_home_events"],*short["randomized"])
assert r(fisher)!=short["reported_fisher_p"]
poss=[]
for n1,n2 in product(*(range(e,n+1) for e,n in zip(short["care_home_events"],short["randomized"]))):
    if [r(100*Fraction(e,n),0) for e,n in zip(short["care_home_events"],[n1,n2])]!=short["event_percents_as_printed"]:
        continue
    pf=fisher2(*short["care_home_events"],n1,n2)
    if r(pf)==short["reported_fisher_p"]:
        poss.append([n1,n2,compact(pf)])
assert poss and any(x[:2]==[173,84] for x in poss)
narrow=[[n1,n2,p] for n1,n2,p in poss
        if [r(100*Fraction(e,n),1) for e,n in zip(short["care_home_events"],[n1,n2])]
        ==short["NIHR_monograph_one_decimal_percent"]]
assert len(narrow)==6 and any(y[:2]==[171,84] for y in narrow)


def feasible_pairs(n,start,end):
    out=[]
    for both in range(max(0,start+end-n),min(start,end)+1):
        rem,new=start-both,end-both
        discordance=rem+new
        p=min(Fraction(1),Fraction(2*sum(comb(discordance,j) for j in range(min(rem,new)+1)),
                                   2**discordance))
        out.append({"both_positive":both,"before_positive_after_negative":rem,
                    "before_negative_after_positive":new,"both_negative":n-both-rem-new,
                    "two_sided_exact_McNemar_P":compact(p)})
    return out
dep=feasible_pairs(A["carers"],*A["depression_caseness_before_after"])
anx=feasible_pairs(A["carers"],*A["anxiety_caseness_before_after"])
assert min(x["two_sided_exact_McNemar_P"] for x in dep)==.125
assert min(x["two_sided_exact_McNemar_P"] for x in anx)==.5
out={
 "Wu_table6":{"experts":W["reported_experts"],"rows":row_votes,"vote_count_totals":totals,
      "rating_count_denominator_by_column":n,"exact_averages":[compact(x) for x in ave],
      "minimum_possible_for_printed_cells":compact(Fraction(minimum,W["reported_experts"])),
      "table6_matching_printed_aggregates":[r(x) for x in ave],
      "minimum_printed_field_difference":.01},
 "Wu_table4_repeated_content":section["meaning_focused"],
 "Wu_screening_positive_control":fig,
 "Wu_risk_of_bias_fraction_search":{"high_blinding_8_1_pct_any_denom_up_to_31":percentages(phigh,31),
       "high_blinding_8_1_pct_examples_up_to_62":percentages(phigh,62),
       "low_risk_percent_positive_controls_denominator_31_numerators":pairpos},
 "Wu_bibliography_links":W["cross_source_row_identity"],
 "START_72_month_n":{"at_least_one_followup_ITT_n":sum(F["HADS_at_any_follow_up"]),
       "at_least_one_followup_fraction":compact(Fraction(222,260)),
       "fully_adjusted_total_n":F["fully_adjusted_model_total_n"],
       "month_72_observed_total":sum(hads[72]),
       "month_72_observed_fraction":compact(Fraction(sum(hads[72]),260)),
       "figure1_exit_accounting":flow},
 "START_72_month_cost_medians":medians,
 "START_HADS_joint_ci":{"point":point,"ci":[lo,hi],"point_above_upper":compact(point-hi),
       "interval_midpoint":compact((lo+hi)/2),"if_point_sign_reversed_difference_from_midpoint":compact(-point-(lo+hi)/2),
       "same_signed_scale_D_plus_A":compact(F["HADS_joint_sensitivity_D_and_CI"][0]+F["HADS_joint_sensitivity_A_and_CI"][0])},
 "START_8_month_fisher_denominator_sensitivity":{"raw_arm_events":short["care_home_events"],
       "fixed_randomized_n_exact_two_sided_fisher_P":compact(fisher),
       "reported_P":short["reported_fisher_p"],
        "compatible_integer_denominator_pairs_if_percent_and_P_both_rounded":poss,
       "compatible_pairs_after_NIHR_monograph_additional_precision":narrow},
 "Amador_same_n_paired_margins_exact_p":{"depression":dep,"anxiety":anx}
}
print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))
