#!/usr/bin/env python3
"""Reproduce diagnostic metrics from published cohort-level integers."""
from fractions import Fraction as F
from pathlib import Path
from math import log
import json
d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
k, b, g = (d[x] for x in ("kwak_full_selected_cohort","bai","bmc_adult"))

def show(x):
    return round(float(x),9)

def div(k,n):
    return F(100*k,n) if n else None

def rates(tp, fn, tn, fp):
    return [div(tp,tp+fn),div(tn,tn+fp),div(tp,tp+fp),div(tn,tn+fn)]

def ok(v,x):
    return v is not None and abs(v-F(x)) <= F(1,2)

def key(m):
    return {"TP_FN_TN_FP":m,"rates_Se_Sp_PPV_NPV_pct":[show(x) if x is not None else None for x in rates(*m)]}

pct = g["same_point_printed_metrics_percent"]
def search(p,n,allfour=True):
    found = []
    for tp in range(p+1):
        for tn in range(n+1):
            m=(tp,p-tp,tn,n-tn)
            if all(ok(v,x) for v,x in zip(rates(*m)[:4 if allfour else 2],pct)):
                found.append(key(m))
    return found

tau = tuple(k[x] for x in ("tp","fn","tn","fp"))
tp,fn,tn,fp = tau
assert tp+fn==k["positive"] and tn+fp==k["negative"]
assert sum(tau)==k["n"]
km = key(tau)
km.update({"accuracy_pct":show(div(tp+tn,k["n"])),
           "sensitivity_minus_whole_cohort_accuracy_pp":show(div(tp,tp+fn)-div(tp+tn,k["n"])),
           "printed_accuracy_pct":k["printed_accuracy_pct"],
           "quoted_in_later_study_as_accuracy_pct":k["subsequently_cited_as_accuracy_pct"]})
x = g["histopathology_arms"]
i,h,m = (x[y] for y in ("inflammatory","benign_label_includes_lamn","mucinous_adenocarcinoma"))
n = i+h+m
full = [(p,n-p,a) for p in range(1,n) for a in search(p,n-p)]
cond = search(h,i,False)
assert full[0][0:2] == (21,10) and len(full)==1
assert full[0][2]["TP_FN_TN_FP"] == (15,6,9,1)
assert search(i,h)==search(h,i)==[]
assert cond[0]["TP_FN_TN_FP"]==(12,5,9,1) and len(cond)==1
assert g["lower_age_limit"]==18
assert b["table3_calcification_feature_present_counts"]==[24,0]
assert b["table3_calcification_feature_absent_counts"]==[16,40]
quasi_summary={"feature_present_by_class":b["table3_calcification_feature_present_counts"],
               "feature_absent_by_class":b["table3_calcification_feature_absent_counts"],
               "reported_univariate_logistic_p":b["table3_printed_univariate_logistic_p"],
               "unpenalized_single_indicator_logit_coefficient_direction":"tends toward positive infinity for LAMN outcome",
               "finite_intercept_limit_if_reference_is_feature_absent":show(log(16/40))}
out={"kwak_formal_table":km,
     "bai_model_scope_note":quasi_summary,
     "independent_BMC_adult":{
         "age_minimum_eligible":g["lower_age_limit"],"pathology_group_sizes":x,"cohort_size":n,
         "if_inflammatory_positive_and_benign_negative":search(i,h),
         "if_benign_positive_and_inflammatory_negative":search(h,i),
         "if_benign_positive_first_two_rates_only":cond,
         "fixed_total_unique_candidate":{"reference_positive":full[0][0],"reference_negative":full[0][1],**full[0][2]}}}
print(json.dumps(out,indent=2,ensure_ascii=False))
