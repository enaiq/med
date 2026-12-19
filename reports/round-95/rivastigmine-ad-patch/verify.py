#!/usr/bin/env python3
"""R95 reproducible checks from distinct public analysis populations."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import erfc, sqrt
from statistics import NormalDist
from pathlib import Path
import json

r=json.loads(Path(__file__).with_name("inputs.json").read_text())
ideal=r["IDEAL"]
o=r["OPTIMA"]

def pct(n,d,places=1):
    return format((Decimal(100)*n/d).quantize(Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP),f".{places}f")

def ppoints(a,da,b,db):
    return round(float(100*(Fraction(a,da)-Fraction(b,db))),8)

n=ideal["safety"]
terms=ideal["preferred_terms"]
assert sum(ideal["randomized"])==1195 and sum(n)==1190 and sum(ideal["completed"])==970
assert [pct(terms["nausea"][i],n[i]) for i in (0,2)]==r["guidelines"]["both_guidelines_GI_label_pct"]==ideal["paper_abstract_nausea_pct_patch_and_capsule"]
assert [pct(terms["vomiting"][i],n[i]) for i in (0,2)]==ideal["paper_abstract_vomiting_pct_patch_and_capsule"]
rates={key:{"n":vals,"pct":[pct(k,d) for k,d in zip(vals,n)],
      "patch10_minus_capsule_pp":ppoints(vals[0],n[0],vals[2],n[2])} for key,vals in terms.items()}

def union_bounds(keys):
    l=[]
    h=[]
    for i in (0,2):
        vals=[terms[x][i] for x in keys]
        l.append(max(vals))
        h.append(min(n[i],sum(vals)))
    return {"counts_patch10": [l[0],h[0]],"counts_capsule":[l[1],h[1]],
            "risk_difference_bounds_pp":[ppoints(l[0],n[0],h[1],n[2]),ppoints(h[0],n[0],l[1],n[2])],
            "pct_patch10":[pct(l[0],n[0]),pct(h[0],n[0])],"pct_capsule":[pct(l[1],n[2]),pct(h[1],n[2])]}

res=[]
for z in o["table2_p348"]:
    lo,hi=z["ci"]; pp=float(z["p"].lstrip("<"))
    contains=(lo<=0<=hi)
    compatible=(pp>=.05)==contains
    mid=(lo+hi)/2
    se=(hi-lo)/(2*1.959963984540054)
    res.append({
      "outcome":z["outcome"],"analysis":z["analysis"],"week":z["week"],"n":z["n"],"CI95":z["ci"],
      "printed_p":z["p"],"includes_zero":contains,"P_less_than_0_05":pp<.05,
      "CI_and_P_0_05_classification_agree":compatible,
      "raw_mean_difference_from_rounded_group_changes":round(z["mean_change"][0]-z["mean_change"][1],10),
      "printed_difference_is_adjusted":z["difference"],
      "first_order_p_from_logical_CI_midpoint_and_width_normal_approximation":round(erfc(abs(mid/se)/sqrt(2)),8)
    })
bad=[x for x in res if not x["CI_and_P_0_05_classification_agree"]]
assert [(x["outcome"],x["analysis"],x["week"]) for x in bad]==[("ADAS-Cog","OC",24)]
d=next(z for z in o["table2_p348"] if z["outcome"]=="ADAS-Cog" and z["analysis"]=="OC" and z["week"]==24)
# Descriptive reconstruction under large-sample z, not a correction of the printed upper limit.
p=float(d["p"])
se_p=abs(d["difference"])/NormalDist().inv_cdf(1-p/2)
upper=d["difference"]+NormalDist().inv_cdf(.975)*se_p

h_ideal=ideal["fixed_sequence"]
secondary=[]
for z in o["table3_p349"]:
    lo,hi=map(lambda x:Decimal(str(x)),z["ci"])
    diff=Decimal(str(z["difference"]))
    mid=(lo+hi)/2
    # With each input rounded to a tenth, any common unrounded center has
    # at most 0.05 pp latitude on each side of a printed center/estimate.
    gap=max(Decimal(0),abs(diff-mid)-Decimal("0.10"))
    secondary.append(dict(z, CI_midpoint=float(mid),minimum_center_gap_after_rounding=float(gap)))
assert all(z["minimum_center_gap_after_rounding"] == 0 for z in secondary)
assert all(d[k] == o["FDA_2012_p101_ADAS_OC24_repeated"][k] for k in ("difference","ci","p"))

out={
 "IDEAL_safety_percentages":rates,
 "IDEAL_marginal_overlap_unknown_joint": {
  "N_or_V":union_bounds(["nausea","vomiting"]),
  "N_or_V_or_D":union_bounds(["nausea","vomiting","diarrhoea"])},
 "IDEAL_formal_fixed_sequence_at_0_05":{
   "first_step_nominal":[h_ideal[0]["nominal_P_values"][0],h_ideal[0]["nominal_P_values"][1]],
   "both_pass":False,"first_step_obstructing_p":.054,
   "second_step_numeric_CI_upper":h_ideal[1]["CI"][1],
   "second_step_numeric_CI_upper_below_margin":h_ideal[1]["CI"][1]<h_ideal[1]["upper_margin"],
   "lower_patch_vs_capsule_in_four_formal_comparisons":False},
 "OPTIMA_table2":res,
 "OPTIMA_table3_visual_symmetric_Wald_checks":secondary,
 "OPTIMA_FDA_2012_OC24_same_reported_estimate_CI_p":o["FDA_2012_p101_ADAS_OC24_repeated"],
 "OPTIMA_exception_even_after_one_decimal_CI_rounding":{
  "CI_upper_printed":d["ci"][1],"CI_upper_possible_lower_bound":round(d["ci"][1]-.05,6),
  "P_printed":p,"P_possible_upper_bound":round(p+.0005,7),
  "illustrative_CI_upper_if_center_and_P_are_taken_as_unrounded_using_normal":round(upper,5)},
 "OPTIMA_nested_populations":{
   "open_label_enrolled":o["open_label_enrolled"],"open_label_exposed":o["open_label_exposed"],
   "randomized":sum(o["randomized_paper_figure1"]),"started_registry":sum(o["double_blind_started_registry"]),
   "completed":sum(o["double_blind_completed"]),"safety_N":o["safety_full_period"],
   "any_AE_pct":[pct(x,y) for x,y in zip(o["safety_any_ae"],o["safety_full_period"])]},
 "China_Zhang_arms_and_ni":{
   "N":sum(r["Zhang_China"]["arms_in_author_abstract"]),
   "estimate":r["Zhang_China"]["ADAS_LS_difference"],"CI":r["Zhang_China"]["ADAS_95CI"],
   "reported_GI_pct":r["Zhang_China"]["author_GI_pct"],
   "predefined_margin":r["Zhang_China"]["predefined_margin"],
   "CI_upper_minus_margin":r["Zhang_China"]["ADAS_95CI"][1]-r["Zhang_China"]["predefined_margin"]},
 "ACTION_core_open_overlay":{
   "core_started":sum(r["ACTION"]["core_started"]),"core_completed":sum(r["ACTION"]["core_completed"]),
   "extension_started":r["ACTION"]["open_extension_started"],
   "extension_exposed":r["ACTION"]["open_extension_exposed"]}
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
