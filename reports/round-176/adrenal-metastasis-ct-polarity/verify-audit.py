#!/usr/bin/env python3
"""Reconstruct published diagnostic aggregates in a single, documented orientation."""
import json
from fractions import Fraction as F
from math import sqrt, comb
from pathlib import Path

data=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
wang=data["wang_2015"]
dai=data["dai_2021"]
fy=data["fuyang_2024"]

def fl(q): return round(float(q),10)
def pct(k,n): return F(100*k,n)
def hits(n, printed, places=1):
    mid=F(str(printed))
    h=F(1,2*10**places)
    return [k for k in range(n+1) if mid-h<=pct(k,n)<=mid+h]

ref=wang["reference_counts"]
det=wang["test_classified_counts"]
n=wang["n"]
pm,pn=ref["metastasis"],ref["adenoma"]
dm=det["metastasis"]
wp=wang["displayed_point"]
compatible={v:[[k,d] for d in range(1,n+1) for k in hits(d,wp[v])] for v in ["sensitivity_pct","specificity_pct"]}
minimum={v:min(d for k,d in lv) for v,lv in compatible.items()}
total_compatible=[(tp,p,tn,q) for tp,p in compatible["sensitivity_pct"] for tn,q in compatible["specificity_pct"] if p+q==n]
known_orientation_hits={label:{"tp":hits(ref[label],wp["sensitivity_pct"]),"tn":hits(n-ref[label],wp["specificity_pct"])} for label in ref}
assert compatible["sensitivity_pct"]==[[45,49]]
assert compatible["specificity_pct"]==[[9,11],[18,22],[27,33],[36,44]] and sum(minimum.values())==60
assert not total_compatible
possible_wang=[[tp,dm-tp,pm-tp,n-pm-dm+tp] for tp in range(max(0,pm+dm-n),min(pm,dm)+1)]
tn_cap=max(z[3] for z in possible_wang)
assert tn_cap==14
assert known_orientation_hits["adenoma"]["tp"]==known_orientation_hits["metastasis"]["tp"]==[]

s=wang["slope"]
a,m=s["adenoma"],s["metastasis"]
h=10**(-s["display_decimals"])/2
diff=m["mean"]-a["mean"]
def abs_t(diff, sd_a, sd_m, na, nm, method):
    if method=="welch":
        v=sd_a**2/na+sd_m**2/nm
    else:
        v=((na-1)*sd_a**2+(nm-1)*sd_m**2)/(na+nm-2)*(1/na+1/nm)
    return diff/sqrt(v)
tt={}
for sample,counts in {"ct_classified_groups":det,"reference_groups":ref}.items():
    na,nm=counts["adenoma"],counts["metastasis"]
    tt[sample]={method:{"absolute_t":fl(abs_t(diff,a["sd"],m["sd"],na,nm,method)),
       "absolute_t_range_with_printed_rounding":[
           fl(abs_t(diff-2*h,a["sd"]+h,m["sd"]+h,na,nm,method)),
           fl(abs_t(diff+2*h,a["sd"]-h,m["sd"]-h,na,nm,method))]} for method in ["welch","pooled"]}
assert min(x["absolute_t_range_with_printed_rounding"][0] for group in tt.values() for x in group.values())>s["reported_t_absolute"]+0.005

reoriented=[]
for group,metric,pm,pn,cutoff,auc,se,sp in dai["points"]:
    cand=[]
    for label,p,q in [("metastasis",pm,pn),("adenoma",pn,pm)]:
        for pt in hits(p,se):
            for nt in hits(q,sp):
                cand.append((label,pt,nt))
    assert len(cand)==1
    label,pt,nt=cand[0]
    if label=="adenoma": pt,nt=nt,pt
    fp,fn=pn-nt,pm-pt
    reoriented.append({"stratum":group,"metric":metric,"cutoff":cutoff,"published_auc":auc,
      "published_sensitivity_specificity_percent":[se,sp],"published_sensitivity_positive_class_from_rounded_counts":label,
      "when_metastasis_positive":{"tp_fp_fn_tn":[pt,fp,fn,nt],"sensitivity_pct":fl(pct(pt,pm)),"specificity_pct":fl(pct(nt,pn)),
       "accuracy_pct":fl(pct(pt+nt,pm+pn))}})

assert len(reoriented)==9 and sum(z["published_sensitivity_positive_class_from_rounded_counts"]=="adenoma" for z in reoriented)==4
def tp(group,method):
    return next(z["when_metastasis_positive"]["tp_fp_fn_tn"][0] for z in reoriented if z["stratum"]==group and z["metric"]==method)
assert [tp("lipid_poor",m) for m in ["plain","absolute","relative"]]==[24,31,33]
assert [tp("lung_lipid_poor",m) for m in ["plain","absolute","relative"]]==[13,13,14]
def paired_tails(a,b,n):
    qq=set()
    for both in range(max(0,a+b-n),min(a,b)+1):
        x,y=a-both,b-both
        dis=x+y
        qq.add(min(F(1),F(2*sum(comb(dis,k) for k in range(min(x,y)+1)),2**dis)))
    return [fl(min(qq)),fl(max(qq))]
rank_state={"lipid_poor":[37,"absolute","relative"],"lung_lipid_poor":[16,"absolute","relative"]}
rank_support={stratum:{
    "relative_minus_absolute_meta_sensitivity_pp":fl(pct(tp(stratum,b)-tp(stratum,a),p)),
    "paired_two_sided_exact_p_possible_range":paired_tails(tp(stratum,a),tp(stratum,b),p)
} for stratum,(p,a,b) in rank_state.items()}
assert rank_support["lipid_poor"]["paired_two_sided_exact_p_possible_range"][0]==0.5
assert rank_support["lung_lipid_poor"]["paired_two_sided_exact_p_possible_range"]==[1.0,1.0]

ft=hits(fy["n_adenoma"],fy["sensitivity_pct"],0)
fn=hits(fy["n_metastasis"],fy["specificity_pct"],0)
assert ft==[37] and fn==[42]
out={
 "wang_2015":{
    "each_reported_rate_integer_numerator_and_denominator_through_50":compatible,
    "min_denominator_each":minimum,
    "min_total_of_two_disjoint_groups":sum(minimum.values()),
    "same_50_compatible_tp_p_tn_n":total_compatible,
    "nominal_groups_integer_counts_each_orientation":known_orientation_hits,
    "if_published_classification_and_roc_point_are_the_same":{
       "number_of_feasible_tables_from_ref_and_predicted_margins":len(possible_wang),
       "adenoma_sensitivity_cap_pct":fl(pct(tn_cap,ref["adenoma"])),
       "metastasis_specificity_cap_pct":fl(pct(tn_cap,ref["adenoma"]))},
    "metastasis_minus_adenoma_slope_displayed":fl(diff),
    "slope_abs_t_both_group_interpretations":tt
 },
 "dai_2021":{
   "rows":reoriented,
   "absolute_and_relative_with_metastasis_positive":rank_support,
   "included_percent_from_initial_counts":{z:fl(pct(dai["retained"][z],dai["candidate"][z])) for z in dai["retained"]}
 },
 "fuyang_2024":{"tp_tn_if_adenoma_positive":[ft[0],fn[0]],
                "simple_sensitivity_specificity_pct":[fl(pct(ft[0],fy["n_adenoma"])),fl(pct(fn[0],fy["n_metastasis"]))]
                }
}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
