#!/usr/bin/env python3
"""Fixed-value checks for two independent cervical cancer RCT reports."""
from fractions import Fraction as F
from json import dumps, loads
from pathlib import Path

d = loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
e,g=d["empower"],d["gog240"]

def grid(n,p):
    return [k for k in range(n+1) if (2*p-1)*n <= 2000*k < (2*p+1)*n]

def grid_pair(ns,ps):
    return [grid(n,p) for n,p in zip(ns,ps)]

def rates(ns,ks):
    return [round(float(F(100*k,n)),9) for n,k in zip(ns,ks)]

def diff(x,y):
    return float(F(str(x))-F(str(y)))

any_ge=e["all_attribution_ge3"]
tr_ge=e["treatment_related_ge3"]
assert sum(e["randomized"])==608 and sum(g["final_2017"]["n"])==452
assert grid_pair(e["safety"],any_ge["percent_tenths"])==[[135],[155]]
assert grid_pair(e["safety"],tr_ge["percent_tenths"])==[[44],[117]]
assert grid_pair(e["randomized"],any_ge["percent_tenths"])==[[],[]]
assert e["china_oncology_2023"]["trae_ge3_percent_tenths"] == e["su_2026"]["trae_ge3_percent_tenths"] == any_ge["percent_tenths"]
assert e["china_oncology_2023"]["masking"] == e["su_2026"]["masking"] != e["pmda_design"]
orig=g["interim_2014"]
cn=g["hans_2022_cn_abstract"]
cn_body=g["hans_2022_cn_results"]
assert cn["pfs_months"]==orig["os_months"]==g["hans_2022_en_abstract"]["os_months"]
assert cn_body["pfs_months"]==orig["pfs_months"] and cn_body["os_hr"]==orig["os_hr"]

result={
   "evaluable":{"empower_itt":e["randomized"],"empower_safety":e["safety"],"gog240_itt":g["final_2017"]["n"]},
   "empower_ge3": {
      "regardless_of_attribution": {"integer_hits_at_safety_n":grid_pair(e["safety"],any_ge["percent_tenths"]),
                                    "integer_hits_at_randomized_n":grid_pair(e["randomized"],any_ge["percent_tenths"]),
                                    "rates_recomputed":rates(e["safety"],any_ge["counts"])},
      "treatment_related": {"integer_hits_at_safety_n":grid_pair(e["safety"],tr_ge["percent_tenths"]),
                             "rates_recomputed":rates(e["safety"],tr_ge["counts"])},
      "per_arm_label_difference_pp":[rates([n],[a-b])[0] for n,a,b in zip(e["safety"],any_ge["counts"],tr_ge["counts"])],
      "reports_printing_regardless_of_attribution_rates_as_related":["China Oncology 2023", "Su 2026"]
   },
   "consensus_os_delta_vs_interim_months":[diff(x,y) for x,y in zip(e["china_oncology_2023"]["os_months"],e["interim_2022"]["os_months"])],
   "consensus_os_delta_vs_final_months":[diff(x,y) for x,y in zip(e["china_oncology_2023"]["os_months"],e["final_2025"]["os_months"])],
   "gog240_cn_abstract_minus_printed_trial_pfs_months":[diff(x,y) for x,y in zip(cn["pfs_months"],orig["pfs_months"])],
   "gog240_ci_labels_same_early_triplet":{"origin":orig["os_ci_level"],"domestic":cn_body["os_ci_level"]},
   "gog240_interim_to_final_os_delta_months":[diff(x,y) for x,y in zip(orig["os_months"],g["final_2017"]["os_months"])]
}
print(dumps(result, ensure_ascii=False, sort_keys=True, indent=2))
