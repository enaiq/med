"""Offline check; use python3 -I verify.py or pass evidence JSON on stdin with --stdin."""
import json
from math import erfc, log, sqrt
from pathlib import Path
import sys

if "--stdin" in sys.argv:
    data = json.load(sys.stdin)
else:
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a = data["aggregate"]
c = a["corin"]
s7, s8 = c["publication_stage7"], c["publication_stage8"]
assert sum(s7["arms"]) == s7["n"] == 128
assert s7["n"] - s8["stage_iia_n"] == s8["stage_ib_n"] == 123
assert c["printed_table"]["dfs"] == s8["dfs"]
assert c["printed_table"]["stageib_n"] == s7["n"] != s8["stage_ib_n"]
assert c["printed_prose"]["km_3y_pct"] == c["registry"]["km_3y_pct"] == s7["km_3y_pct"] != s8["km_3y_pct"]
assert c["printed_prose"]["landmark_p"] == s7["landmark_p"] == s8["landmark_p"]
assert c["printed_prose"]["drug"] == c["registry"]["experimental"] != c["printed_table"]["drug"]
assert c["printed_prose"]["comparator"] == c["registry"]["comparator"] != c["printed_table"]["comparator"]
assert c["registry"]["official_title_stage"] != c["registry"]["eligibility_stage"]
n = a["alina"]
assert sum(n["arm_n"]) == 257
assert sum(n["arm_n"]) - sum(n["stage_ii_iiia_n"]) == 26
assert n["printed_table_comparator"] != n["printed_prose_comparator"] == n["trial_comparator"]
assert n["dfs_itt"] != n["dfs_stage_ii_iiia"]
r = a["radiant"]
assert r["printed_itt_dfs"][-1] == r["printed_ib_dfs"][-1] == r["trial_itt"]["dfs"][-1]
assert r["printed_general_os"] == [round(v, 2) for v in r["trial_mutation_subset"]["os"][:3]]
assert r["printed_general_os"] != [round(v, 2) for v in r["trial_itt"]["os"][:3]]
assert r["printed_ib_dfs"][:3] == [round(v, 2) for v in r["trial_stage_ib"]["dfs"]]
hr, lo, hi = r["trial_stage_ib"]["dfs"]
z95 = 1.959963984540054
se = log(hi / lo) / (2 * z95)
wald_p = erfc(abs(log(hr)) / se / sqrt(2))
# Wide intervals from rounding each published value to two decimals.  A
# common-log-Wald interval could have at most the z implied by these
# deliberately independent extremal choices.
hp, lp, up, pp = r["printed_ib_dfs"]
delta = .005
min_se = log((up - delta) / (lp + delta)) / (2 * z95)
max_z = max(abs(log(hp-delta)),abs(log(hp+delta))) / min_se
lower_p_bound = erfc(max_z / sqrt(2))
assert lower_p_bound > pp and lower_p_bound <= wald_p
d = a["adaura"]
assert d["printed_mdfs"] == d["original_dfs_followup"]["mdfs"]
assert d["original_dfs_followup"]["cutoff"] != d["planned_os_cutoff"]
assert d["original_dfs_followup"]["formal_testing"] is False
out = {
  "CORIN_reclassified_count": s7["n"]-s8["stage_ib_n"],
  "CORIN_reclassified_pct": (s7["n"]-s8["stage_ib_n"])/s7["n"]*100,
  "CORIN_KM_3y_difference_pp_edition7": round(s7["km_3y_pct"][0]-s7["km_3y_pct"][1],8),
  "CORIN_KM_3y_difference_pp_edition8": round(s8["km_3y_pct"][0]-s8["km_3y_pct"][1],8),
  "CORIN_HR_reduction_pct_edition7": round(100*(1-s7["dfs"][0]),8),
  "CORIN_HR_reduction_pct_edition8": round(100*(1-s8["dfs"][0]),8),
  "ALINA_ITT_n":sum(n["arm_n"]),
  "ALINA_stageIB_n":sum(n["arm_n"])-sum(n["stage_ii_iiia_n"]),
  "RADIANT_stageIB_log_wald_two_sided_p_approx":wald_p,
  "RADIANT_stageIB_log_wald_p_bound_with_rounding":lower_p_bound,
  "ADAURA_identical_published_median_and_CI_cells":True
}
print(json.dumps(out,ensure_ascii=False,indent=2))
