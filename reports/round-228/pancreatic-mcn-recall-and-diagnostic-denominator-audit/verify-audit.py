#!/usr/bin/env python3
"""Reproduce published pancreatic MCN aggregate denominators, offline."""

from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def display_ratio(k,n,digits,to_percent=False):
    value=Decimal(k*(100 if to_percent else 1))/Decimal(n)
    return float(value.quantize(Decimal(1).scaleb(-digits),rounding=ROUND_HALF_UP))

def matrix_stats(m,i):
    rows=[sum(r) for r in m]
    cols=list(map(sum,zip(*m)))
    assert sum(rows)==sum(cols)
    tp=m[i][i]
    return {
        "pathology_by_class":cols,
        "prediction_by_class":rows,
        "precision_recall_F1_as_fractions":[str(r) for r in (F(tp,rows[i]),F(tp,cols[i]),F(2*tp,rows[i]+cols[i]))],
        "precision_recall_F1":[display_ratio(tp,rows[i],3),display_ratio(tp,cols[i],3),display_ratio(2*tp,rows[i]+cols[i],3)],
        "overall_accuracy":display_ratio(sum(m[k][k] for k in range(len(m))),sum(cols),3),
    }

def numerator(n, rate, digits, percent=False):
    return [k for k in range(n+1) if display_ratio(k,n,digits,percent)==rate]

q=d["qims"]
i=q["class_order"].index("MCN")
dev=matrix_stats(q["development"]["table3_matrix"],i)
test=matrix_stats(q["test"]["table3_matrix"],i)
final=matrix_stats(q["test"]["table4_final_multiclass_matrix"],i)
assert dev["precision_recall_F1"]==q["development"]["table3_mcn_precision_recall_f1"]
assert test["overall_accuracy"]==q["test"]["table3_overall_accuracy"]
assert test["precision_recall_F1"]==[0.692,0.900,0.783]
assert final["precision_recall_F1"][1]==1.0

human={}
for k,s in q["preoperative_report"].items():
    n = s["pathology_n"]
    m=q["class_order"].index(k)
    assert dev["pathology_by_class"][m]+test["pathology_by_class"][m]==n
    counts=[numerator(n,x,2,True) for x in s["rates_percent"]]
    human[k]={"role_order":q["human_vision_preoperative_roles"],"pathology_n":n,
              "numerator_candidates_at_printed_rates":counts,
              "stated_ambiguous":s["stated_ambiguous"],
              "stated_ambiguous_fraction_recomputed_pct":display_ratio(s["stated_ambiguous"],n,2,True)}
assert human["SCN"]["numerator_candidates_at_printed_rates"]==[[5],[33],[9]]
assert human["MCN"]["numerator_candidates_at_printed_rates"]==[[],[33],[]]
assert human["IPMN"]["numerator_candidates_at_printed_rates"]==[[29],[20],[2]]
assert human["IPMN"]["stated_ambiguous_fraction_recomputed_pct"]==43.14

p = d["nanchang_table4"]
np,nn=p["pathology_n"]
def at_most(n, r):
    return [[k,h] for h in range(1,n+1) for k in numerator(h,r,4)]
ca=p["CA19_9_sensitivity_specificity"]
la=p["LA_sensitivity_specificity"]
assert [numerator(np,ca[0],4),numerator(nn,ca[1],4)]==[[21],[32]]
assert [numerator(np,la[0],4),numerator(nn,la[1],4)]==[[],[]]
possible=[at_most(np,la[0]),at_most(nn,la[1])]
assert possible==[[[34,43]],[[9,17],[18,34]]]
print(json.dumps({
  "qims_table3_development_mcn":dev,
  "qims_table3_test_mcn_recomputed":test,
  "qims_table3_test_mcn_printed_precision_recall_F1":q["test"]["table3_mcn_precision_recall_f1"],
  "qims_table4_final_test_mcn":final,
  "qims_radiologist_report_by_pathological_class":human,
  "nanchang_adult_CA19_9_full_group_controls":[[21,44],[32,35]],
  "nanchang_adult_LA_allowed_subsets_by_positive_negative_class":possible
},ensure_ascii=False,sort_keys=True,indent=2))
