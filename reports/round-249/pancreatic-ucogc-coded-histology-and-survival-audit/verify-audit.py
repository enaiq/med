#!/usr/bin/env python3
"""Offline verification from public clinical and bibliographic aggregates."""
from decimal import Decimal, ROUND_HALF_UP, ROUND_DOWN
from pathlib import Path
import json

z=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
D=Decimal

def show(x,p):
    return format(x.quantize(D(10)**-p,rounding=ROUND_HALF_UP),"f")

def log_wald(x):
    pt=D(x["hr"])
    lo,hi=map(D,x["interval"])
    h=D("0.005")
    center=(lo*hi).sqrt()
    centers=[((lo-h)*(hi-h)).sqrt(),((lo+h)*(hi+h)).sqrt()]
    window=[pt-h,pt+h]
    jointly_possible=window[0]<centers[1] and centers[0]<window[1]
    return {"center_from_printed_limits":show(center,9),
            "possible_center_bounds": [show(v,9) for v in centers],
            "point_rounding_window": [show(v,3) for v in window],
            "overlap": jointly_possible,"printed_point_in_printed_limits":lo<=pt<=hi}

a=z["xu"]; c=z["citation"]; h=z["adult_muraki"]
w1,w2=log_wald(a["pre_match"]),log_wald(a["post_match"])
assert not w1["overlap"] and w2["overlap"] and w1["printed_point_in_printed_limits"]
assert c["data_xu"]==[a["target"],a["pre_match"]["mOS_target_comparator_months"][0]]+a["published_target_subgroups_mOS_months"]
assert a["matched_comparator"]==3*a["matched_target"]==3*a["target"]
years_months=D(h["published_median_years"])*12
assert int(show(years_months,0))==c["data_muraki_median_months"]
assert h["published_5y_percent"]==c["data_muraki_5y_percent"]
s=z["standards"]; p=z["domestic_published_count_check"];g=z["gao_abstract"]
morph=s["current_nci_rare_recode"]["rare_target_morphology"]
assert a["published_target_histology"]==s["domestic_2026_pathology"]["pdac_nos"]
assert morph+"/3"==s["domestic_2026_pathology"]["ogc_undifferentiated_carcinoma"]
y=D(p["specific_type_cases"])*100/D(p["all_pancreatic_malignancies"])
assert show(y,1)==p["printed_percent"]
q=g["elevated_markers"]; e=g["printed_whole_percent"]; N=g["total"]
rounded=[i for i in range(q,N+1) if int(show(D(q)*100/D(i),0))==e]
truncated=[i for i in range(q,N+1) if int((D(q)*100/D(i)).quantize(D(1),rounding=ROUND_DOWN))==e]
assert rounded==[] and truncated==[12]

out={
 "printed_code_roles":{"xu_target":a["published_target_histology"],"xu_comparator":a["published_comparator_histology"],
    "nci_current_site_and_morphology":[s["current_nci_rare_recode"]["site"],morph],
    "domestic_2026":s["domestic_2026_pathology"]},
 "conditional_standard_log_wald":{"pre_match":w1,"post_match":w2},
 "citation_xu":{"reference_number":c["reference_xu"],"printed_group_total_and_OS_values":c["data_xu"]},
 "citation_muraki":{"reference_number":c["reference_muraki"],"adult_ages":h["age_range_years"],
    "patients":h["patients"],"median_months_converted":show(years_months,2),"paper_5y_percent":h["published_5y_percent"]},
 "domestic_aggregate_control":{"fraction":[p["specific_type_cases"],p["all_pancreatic_malignancies"]],"percent":show(y,9)},
 "gao_abstract_whole_percent_check":{"denom_actual_not_inferred":True,"rate_if_13":show(D(q)*100/D(N),9),
    "rate_if_12":show(D(q)*100/12,9),"nearest_integer_candidates":rounded,"whole_percent_truncation_candidates":truncated}
}
print(json.dumps(out,ensure_ascii=False,indent=2))
