#!/usr/bin/env python3
"""Offline diagnostic-rate arithmetic using exact fractions and aggregate inputs."""
import json
from itertools import product
from pathlib import Path
from fractions import Fraction as F

d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
y=d["yuan_2018"]; l=d["liu_2024"]; c=d["same_issue_characteristic_2024"]
def fl(q): return round(float(q),10)
def pct(k,n): return F(100*k,n)
def box(v,places=1):
    m=F(str(v)); h=F(1,2*(10**places))
    return m-h,m+h
def box_hits(n,v,places=1):
    a,b=box(v,places)
    return [k for k in range(n+1) if a*n<=100*k<=b*n]
def within(z,v):
    a,b=box(v)
    return a<=z<=b
def table_from_margin(p,n,s,t):
    return [[tp,n-tn,p-tp,tn] for tp in box_hits(p,s) for tn in box_hits(n,t)]

yr=y["validation_reported_percent"]
slo,shi=box(yr["sensitivity"]); tlo,thi=box(yr["specificity"]); alo,ahi=box(yr["accuracy"])
assert alo<ahi==slo<tlo
# The inclusive equality of upper-accuracy and lower-sensitivity still requires zero negative weight.
# Search pointwise-compatible tables using Se/Sp and then both predictive values, with each rounding
# interval widened conservatively to include both half-unit endpoints.
cap=400
slst=[(n,k) for n in range(1,cap) for k in box_hits(n,yr["sensitivity"])]
tlst=[(n,k) for n in range(1,cap) for k in box_hits(n,yr["specificity"])]
found=[]
for p,tp in slst:
    for n,tn in tlst:
        if p+n>cap: break
        fp=n-tn; fn=p-tp
        if min(tp+fp,fn+tn)==0: continue
        if within(pct(tp,tp+fp),yr["ppv"]) and within(pct(tn,tn+fn),yr["npv"]):
            found.append((p+n,tp,fp,fn,tn))
lo=min(v[0] for v in found)
wit=[list(v[1:]) for v in found if v[0]==lo]
assert lo==366 and wit==[[145,14,15,192]]
assert y["total_article_population"]<lo
tp,fp,fn,tn=wit[0]
witness_rates={"sensitivity":fl(pct(tp,tp+fn)),"specificity":fl(pct(tn,tn+fp)),
               "ppv":fl(pct(tp,tp+fp)),"npv":fl(pct(tn,tn+fn)),
               "accuracy":fl(pct(tp+tn,tp+fp+fn+tn))}

n=l["total"]; np=l["reference_positive"]; nn=l["reference_negative"]
assert np+nn==n
lr=l["combined_reported_percent"]
s,t,a=lr["sensitivity"],lr["specificity"],lr["accuracy"]
lts=table_from_margin(np,nn,s,t)
assert lts==[[109,26,12,302]]
t1,f1,f2,t2=lts[0]
com=box_hits(n,a)
assert com==[408]
p=F(np,n)
acc_possible_raw_from_rates=[fl(p*ss+(1-p)*tt) for ss,tt in zip(box(s),box(t))]
assert box(a)[1]<acc_possible_raw_from_rates[0]
# Prevalence of a single common point from three printed rates; corner extrema suffice
# since the three bands are ordered and the rational function is monotone in each argument.
p_box=[(T-A)/(T-S) for S,T,A in product(box(s),box(t),box(a))]
assert min(p_box)==F(55,100) and max(p_box)==F(65,100)
pr=c["pleural_contact_ratio_reported_percent"]
ct=table_from_margin(c["reference_positive"],c["reference_negative"],pr["sensitivity"],pr["specificity"])
assert ct==[[45,32,26,99]]
out={
 "yuan_2018":{
    "reported_accuracy_interval_pct":[fl(alo),fl(ahi)],
    "reported_sensitivity_interval_pct":[fl(slo),fl(shi)],
    "reported_specificity_interval_pct":[fl(tlo),fl(thi)],
    "no_common_accuracy_if_both_class_weights_positive":True,
    "combined_four_rate_counts_at_most_reported_study_total":sum(z[0]<=y["total_article_population"] for z in found),
    "minimum_total_for_common_sensitivity_specificity_ppv_npv":lo,
    "synthetic_minimum_integer_tp_fp_fn_tn":wit,
    "synthetic_minimum_recomputed_rates_pct":witness_rates,
    "enumerated_through_total_n":cap
 },
 "liu_2024":{
   "same_point_nominal_tp_fp_fn_tn":lts[0],
   "prevalence_pct":fl(100*p),
   "prevalence_percent_range_if_all_three_rates_share_one_point":[fl(100*min(p_box)),fl(100*max(p_box))],
   "accuracy_from_table_pct":fl(pct(t1+t2,n)),
   "accuracy_percent_range_from_sensitivity_and_specificity_with_printing_slack":acc_possible_raw_from_rates,
   "correct_counts_for_printed_accuracy":com,
   "correct_count_difference":t1+t2-com[0]
 },
 "same_issue_2024_202_case_rate_positive_control":{
    "tp_fp_fn_tn":ct[0],"empirical_sensitivity_pct":fl(pct(ct[0][0],c["reference_positive"])),
    "empirical_specificity_pct":fl(pct(ct[0][3],c["reference_negative"]))
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
