#!/usr/bin/env python3
"""Independently recompute printed group-level statistics from local JSON."""
from decimal import Decimal, ROUND_HALF_UP
from itertools import product
import json
from math import sqrt
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pct(n, d, digits=1):
    return format((Decimal(100) * n / d).quantize(
        Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP
    ), "f")

def abs_smd(counts, ns):
    p, q = (n / d for n, d in zip(counts, ns))
    return abs(p - q) / sqrt((p * (1 - p) + q * (1 - q)) / 2.0)

def fixed_sensp(pn, rates):
    p, n = pn
    return [[tp,p-tp,tn,n-tn] for tp,tn in product(range(p+1),range(n+1))
            if [pct(tp,p),pct(tn,n)] == rates]

H = D["huang"]
hrows = []
for row in H["smd_rows"]:
    smd = abs_smd(row["counts"], H["matched_group_sizes"])
    assert f"{smd:.3f}" == "0" + row["printed"]
    hrows.append(dict(row, recomputed=smd, below_printed_negligible_threshold=smd < 0.1))
assert [x["label"] for x in hrows if x["dagger"]] == H["prose_residual_labels"]
assert [x["label"] for x in hrows if not x["below_printed_negligible_threshold"]] == H["prose_residual_labels"]

K = D["kim"]
C = K["imaging_people"]
total = sum(K["full_pathology"])
ctn, usn = C["both"] + C["ct_only"], C["both"] + C["us_only"]
assert sum(C.values()) == total == 119
assert sum(K["ct_pathology"]) == ctn == 107
assert sum(K["ct_measureable_table"]) == K["ct_measureable_total"] == 98
ct_five_prose = [pct(v,K["ct_measureable_prose"][1]) for v in K["ct_noninvasive_feature_counts"]]
ct_five_table = [pct(v,K["ct_measureable_table"][1]) for v in K["ct_noninvasive_feature_counts"]]
assert ct_five_table == K["ct_noninvasive_printed_pct"]
assert ct_five_prose != ct_five_table and sum(K["ct_measureable_prose"]) == 96
ct_grid = fixed_sensp(K["ct_pathology"],K["ct_published_se_sp_pct"])
assert ct_grid == [[27,18,53,9]]

usp0, usn0 = K["us_measurable_pathology"]
within_full_total = [
    {"p_n":[p,usn-p],"quad":qr}
    for p in range(1,usn)
    for qr in fixed_sensp([p,usn-p],K["us_published_se_sp_pct"])
]
eligible_full_within_lower_bounds = [
    x for x in within_full_total if x["p_n"][0]>=usp0 and x["p_n"][1]>=usn0
]
assert within_full_total == [{"p_n":[29,49],"quad":[11,18,43,6]}]
assert eligible_full_within_lower_bounds == []

W,A = D["wan"],D["adsay"]
n_old = sum(W["gallbladder_old_labels"])
n_reread = sum(W["gallbladder_reread_dysplasia_vs_invasion"])
invasion = W["gallbladder_reread_dysplasia_vs_invasion"][1]
assert n_old == n_reread == 32 and pct(invasion,n_reread) == W["gallbladder_printed_invasion_pct"]
output = {
  "matched_smd":hrows,
  "types_of_comparators_rather_than_histology_confirmation":H["clinical_proxy_group_before"],
  "ct_partitions": {
      "full_total_patients":total,"ct_patient_total":ctn,"us_patient_total":usn,
      "prose_ct_measurable_total":sum(K["ct_measureable_prose"]),
      "table_ct_measurable_total":sum(K["ct_measureable_table"]),
      "five_pct_using_prose_56":ct_five_prose,"five_pct_using_table_58":ct_five_table,
      "all_ct_positive_control_quads_tp_fn_tn_fp":ct_grid,
  },
  "us_equal_weight_single_set_conditional": {
      "all_rate_candidates_at_n78":within_full_total,
      "class_totals_under_measurable_lower_bounds":
          [[i, usn-i] for i in range(usp0,usn-usn0+1)],
      "rate_candidates_after_measurable_lower_bounds":eligible_full_within_lower_bounds,
  },
  "references_and_historical_conventions": {
      "wan_gallbladder_reread_invasion_pct":pct(invasion,n_reread,3),
      "adsay_same_its_own_definition_invasion_pct":pct(sum(A["invasive_subgroups"]),A["n"],6)
  }
}
print(json.dumps(output, ensure_ascii=False, sort_keys=True, indent=2))
