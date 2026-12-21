#!/usr/bin/env python3
"""Offline check of published CFT group fields and credit only."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

z=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
D=Decimal
r=z["tsai_review"]

def val(k,n):
    return D(k)*100/D(n)

def show(v, d):
    return format(v.quantize(D(10)**-d,rounding=ROUND_HALF_UP),"f")

e,c=r["eus"],r["ct"]
E,C=e["evaluable"],c["evaluable"]
list_n=[k for k in range(E+1) if show(val(k,E),1)==e["results_printed_acoustic_shadowing_percent"]]
assert list_n==[5] and e["table2_acoustic_shadowing_count"]==e["discussion_calcification_count"]==6
N=E+C-r["table2_both_modalities"]
d=r["table2_calcification_in_both"]
t=e["table2_acoustic_shadowing_count"]+c["calcification_count"]-d
a=list_n[0]+c["calcification_count"]-d
assert [t,N]==r["table2_joint_calcification"] and show(val(t,N),1)==r["table2_joint_percent"]
assert show(val(e["iso_hypoechoic_count"],E),1)==e["iso_hypoechoic_printed_percent"]
assert show(val(c["calcification_count"],C),1)==c["calcification_printed_percent"]
g=r["gist_child_comparator_as_printed"]
m,b=D(g["abstract_percent"]),D(g["results_percent"])
assert b==D(g["table4_percent"]) and b/m==10 and g["abstract_p"]==g["results_p"]
w=z["wuhan_bounded_adults"]
assert w["women"]+w["men"]==w["total"] and min(w["age_years"])>=18
out={
 "eus_shared_printed_evaluable_denominator": E,
 "results_acoustic_shadowing_count_implied": list_n,
 "table2_acoustic_shadowing_count": e["table2_acoustic_shadowing_count"],
 "separate_eus_iso_hypoechoic_and_ct_rate_controls":[e["iso_hypoechoic_printed_percent"],c["calcification_printed_percent"]],
 "union_if_same_evaluable_people_and_same_marker":{
    "evaluated_modality_sizes":[E,C],"overlap_people":r["table2_both_modalities"],
    "overlap_both_positive":d,"union_n":N,"table2_count":t,"table2_percent":show(val(t,N),1),
    "substitute_results_acoustic_count":a,"substitute_percent":show(val(a,N),1)},
 "gist_comparison_print_only":{
    "abstract_percent":g["abstract_percent"],"results_table4_percent":g["table4_percent"],
    "ratio_of_printed_values":show(b/m,0),"difference_in_percentage_points":show(b-m,2),
    "same_printed_p":g["abstract_p"],"cft_child_field_percent":show(val(r["printed_childlike_group_count"],r["total_gastric_cft_patients"]),1)},
 "adult_wuhan_source":w
}
print(json.dumps(out,ensure_ascii=False,indent=2))
