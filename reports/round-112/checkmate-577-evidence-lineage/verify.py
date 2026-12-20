#!/usr/bin/env python3
"""Reproduce the CheckMate 577 audit from public aggregate transcriptions."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = Decimal
E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def q(x, ndigits="0.1"):
    return x.quantize(D(ndigits), rounding=ROUND_HALF_UP)


def pct(count, n, ndigits="0.1"):
    return q(100 * D(count) / D(n), ndigits)


def via_arm(counts, denoms, ndigits="0.1"):
    return [pct(c, n, ndigits) for c, n in zip(counts, denoms)]


p = E["populations"]
rand, safe = p["randomized"], p["treated"]
n = sum(rand)
assert n == 794 and sum(safe) == 792
assert [r-t for r,t in zip(rand,safe)] == [0,2]
squamous, adeno = sum(p["squamous_fda"]), sum(p["adeno_fda"])
assert [squamous, adeno, n - squamous - adeno] == [230,563,1]
assert [pct(squamous,n),pct(adeno,n)] == [D("29.0"),D("70.9")]
assert p["sttt_table_arm_n"] == rand and p["sttt_table_type"] == "ESCC"
print("populations:", n, sum(safe), "; squamous:", squamous, "; adenocarcinoma:", adeno)

o = E["overall"]
assert o["sttt_table_medians"] == o["primary_dfs_medians_ne_jm"]
assert o["sttt_prose_label_for_same_medians"] == "DFS" and o["sttt_table_label_for_medians"] == "OS"
assert [str(q(D(x))) for x in o["primary_dfs_medians_registry_display"]] == o["primary_dfs_medians_ne_jm"]
assert [str(q(D(x))) for x in o["registry_os_medians"]] == o["asco_2025_os_medians"]
assert o["chinese_table1_dfs_ci_label"] == o["primary_dfs_hr_ci_p"][1:4]
assert o["chinese_rec10_dfs_ci_label"] != o["primary_dfs_nominal_fda_ci"]
assert o["asco_2025_os_hr_ci_p"][0::4] == o["registry_os_hr_ci_p"][0::4]
assert o["registry_os_hr_ci_p"][1:4] == ["95","0.070","1.03"]
assert o["ctis_os_hr_ci_p"] == o["registry_os_hr_ci_p"]
assert o["ctis_os_medians"] == o["registry_os_medians"]
assert [[str(q(D(x))) for x in interval] for interval in o["registries_os_median_full_range_fields"]] == o["asco_2025_os_median_95_ci"]

# Conditional diagnostic: a conventional log-symmetric HR interval.
hr, _, lower, upper, _ = [D(x) for x in o["registry_os_hr_ci_p"]]
half_unit = D("0.005")
required_lower = hr ** 2 / upper
possible_min = (hr-half_unit)**2/(upper+half_unit)
possible_max = (hr+half_unit)**2/(upper-half_unit)
assert q(required_lower,"0.0001") == D("0.7015")
assert [q(possible_min,"0.0001"),q(possible_max,"0.0001")] == [D("0.6899"),D("0.7132")]
assert lower + D("0.0005") < possible_min
print("OS registry lower", lower, "; conditional required lower:", q(required_lower,"0.0001"),
      "; from displayed rounding:", q(possible_min,"0.0001"), q(possible_max,"0.0001"))

c = E["cps_post_hoc"]
assert sum(c["cases"].values()) == 666 and pct(666,n) == D("83.9")
listed, source, low = [[D(m) for m in c[k]] for k in
    ("cn_rec3_and_en_rec3_gte5_medians","asco_guideline_gte5_medians","asco_guideline_lt5_medians")]
assert listed[0] == source[0] and source[1]-listed[1] == D("9.0")
assert [a-b for a,b in [listed,source,low]] == [D("28.2"),D("19.2"),D("5.2")]
assert [q(a/b,"0.01") for a,b in [listed,source]] == [D("24.50"),D("2.88")]
print("CPS ≥5, reported and source median differences:", listed[0]-listed[1], source[0]-source[1])

s = E["safety"]
assert s["lba9_safety_n"] == safe and s["lba9_eligibility_n"] == rand
ss, dt, imm = (s[k] for k in ("lba9_any_serious_treatment_related",
 "lba9_any_treatment_related_leading_to_discontinuation","fda_any_immune_related_t_e_ae"))
assert via_arm(ss,safe,"1") == s["lba9_display_any_serious_treatment_related"]
assert via_arm(dt,safe,"1") == s["lba9_display_any_treatment_related_dt"]
assert via_arm(imm,safe) == [D("30.1"),D("6.9")]
assert max(s["lba9_display_any_serious_treatment_related"] + s["lba9_display_any_treatment_related_dt"]) == 9
selected = s["asco_2021_selected_trae_counts_nivolumab"]
assert [pct(selected[k],safe[0]) for k in ("skin","endocrine","gastrointestinal")] == [D("24.4"),D("17.5"),D("17.1")]
print("IR-TEAE %:", *via_arm(imm,safe), "; maximum selected category lower bound:", pct(max(selected.values()),safe[0]))

pre = E["preoperative"]
assert sum(pre["prior_concurrent_crt_s1"]) == 789
pac, high = (sum(pre[k]) for k in ("prior_paclitaxel_carboplatin_s1","prior_rt_above_50_4_gy_s1"))
assert [pac, high, pct(pac,n), pct(high,n)] == [563,152,D("70.9"),D("19.1")]
assert D(pre["consensus_listed_dose_gy"]) < D("50.4")
post = E["postoperative"]
assert [post["registry_two_week_cycles"],post["registry_four_week_cycles"],post["english_table_1_four_week_cycles_only"]] == [8,9,13]
print("preoperative controls:", pac, "paclitaxel/carboplatin;", high, "above 50.4 Gy")
print("All aggregate checks passed.")
