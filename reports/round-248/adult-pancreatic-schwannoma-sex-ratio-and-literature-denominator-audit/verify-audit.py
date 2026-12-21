#!/usr/bin/env python3
"""Independent offline recheck of publicly printed group aggregates."""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

p = Path(__file__).with_name("aggregate-inputs.json")
z = json.loads(p.read_text(encoding="utf-8"))
D = Decimal

def div(k,n):
    return D(k)/D(n)

def show(d,p):
    return format(d.quantize(D(10)**-p,rounding=ROUND_HALF_UP),"f")

def ratio_candidates(n, literal, digits):
    return [[n-m,m] for m in range(1,n) if show(div(n-m,m),digits)==literal]

f = z["fujian_cancer_imaging"]
a, r, d = f["adult_case_series"], f["literature_review"], f["discussion"]
x, g, k = z["zhejiang_review"], z["guangzhou_review"], z["china_medical_univ_2007"]
l = ratio_candidates(r["n"],r["printed_female_to_male"],2)
q = d["printed_female_to_male"]
assert a["women"]+a["men"]==a["n"] and l==[[18,7]] and a["n"]+r["n"]==d["mentions_combined_number"]
both = [a["women"]+l[0][0],a["men"]+l[0][1]]
alt = ratio_candidates(sum(both),q,1)
assert both==[23,8] and not ratio_candidates(a["n"],q,1) and alt==[[22,9]]
conditional_adult = [v-w for v,w in zip(alt[0],l[0])]
assert conditional_adult==[4,2]
small_controls = [show(100*div(n,a["n"]),0) for n in a["separate_published_comparison_counts"]]
assert small_controls==a["separate_published_percent"]
x_fields = ["malignant","benign","unspecified"]
x_perc = [show(100*div(x[name],x["total"]),2) for name in x_fields]
assert sum(x[n] for n in x_fields)==x["total"] and x_perc==x["printed_percent"]
assert g["past_cases"]+g["additional_own"]==g["total"]
assert show(100*div(g["malignant"],g["total"]),1)==g["printed_malignant_percent"]
assert show(100*div(g["total"]-g["malignant"],g["total"]),1)==g["printed_approx_benign_percent"]
assert k["foreign_published"]+k["domestic_published"]+k["additional_own"]==k["total"]

out = {
    "fujian": {
        "published_adult_pair_female_male": [a["women"],a["men"]],
        "published_adult_pair_ratio": show(div(a["women"],a["men"]),1),
        "whole_adult_group_ratio_candidates_matching_discussion": ratio_candidates(a["n"],q,1),
        "literature_ratio_at_fixed_n_25_candidates": l,
        "literature_ratio_recomputed_to_two_digits": show(div(*l[0]),2),
        "conditional_joint_pair": both,
        "conditional_joint_ratio": show(div(*both),3),
        "conditional_joint_ratio_one_decimal": show(div(*both),1),
        "joint_n_31_pair_matching_discussion_ratio": alt,
        "joint_candidate_minus_literature_pair": conditional_adult,
        "separate_printed_percent_control": small_controls
    },
    "zhejiang": {"total": x["total"], "three_histology_categories": dict(zip(x_fields,[x[n] for n in x_fields])),
                 "three_printed_percentages_reproduced": x_perc},
    "guangzhou": {"literature_cases_plus_one": g["past_cases"]+g["additional_own"],
        "malignant_count":g["malignant"], "unrounded_malignant_percent":show(100*div(g["malignant"],g["total"]),9),
        "one_decimal":show(100*div(g["malignant"],g["total"]),1), "fujian_reference_number":g["ref_in_fujian"]},
    "early_domestic_review": {"total":k["total"],"published_groups_plus_own":[k["foreign_published"],k["domestic_published"],k["additional_own"]]}
}
print(json.dumps(out,ensure_ascii=False,indent=2))
