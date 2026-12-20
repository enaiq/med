"""Deterministic checks of public aggregate values.  Run python3 -I verify.py."""
import json
from pathlib import Path
import sys

all_data = json.load(sys.stdin) if '--stdin' in sys.argv else json.loads(
    Path(__file__).with_name('evidence.json').read_text(encoding='utf-8'))
v = all_data["values"]
d, a = v["design"], v["alpha"]
p, i, f, s = v["pfs_bicr"], v["os_interim"], v["os_final"], v["sec_interim"]
c, g = v["cmar_table5_rose"], v["gocm_arms"]
h, t, k = v["histology"], v["taxane"], v["power_sentence"]

n = sum(d["randomized"])
assert n == 381 and sum(d["treated"]) == 378
assert d["amendment4_date"] < d["sap_v1_date"] < d["primary_lock"]
assert d["primary_lock"] < d["fda_discussion_after_results"] < d["final_lock"] < d["fda_approval"]
assert abs(a["family"]-a["pfs_initial"]-a["os_initial"]) < 1e-12
assert abs(a["family"]-a["os_i_after_recycle"]-a["os_f_after_recycle"]) < 1e-12
assert p["p"] < a["pfs_initial"]
assert i["p"] > a["os_i_after_recycle"]
assert f["p"] < a["os_f_after_recycle"]
assert round(i["p"], 3) == s["p"] == c["os_p"]
assert c["median_os_month"] == i["median_month"] != f["median_month"]
assert round(i["median_month"][0], 1) == s["median_month"][0]
assert i["hr_ci"][0] == s["hr"] == c["os_hr"]
assert c["median_pfs_month"] == p["median_month"]
assert round(p["p"],3) == c["pfs_p"]
assert set(g["original_rose_comparator_options"]) == {"nab-paclitaxel"}
assert len(g["printed_comparator_options"]) == 4
extra = sorted(set(g["printed_comparator_options"])-set(g["original_rose_comparator_options"]))
assert set(extra) == set(g["mir_comparator_options_in_same_article"])
assert g["original_rose_itt_control"] == d["randomized"][1]
assert k["published_approx_event_count"] == k["fda_os_planned_events"] == d["final_os_planned_approx_events"]
assert k["fda_pfs_planned_events"] == d["primary_pfs_planned_events"]
assert k["published_approx_event_count"] != k["fda_pfs_planned_events"]
assert k["final_lancet_published_label"] != k["next_sentence_model_endpoint"]
assert sum(h["all_histology_counts_fda"]) == n
assert sum(t["interval_denoms"]) == t["ever_prior_count"] == 379
assert sum(t["last_regimen_denoms"]) == n
out = {
    "p_to_alpha":{"pfs_bicr":round(p["p"]/a["pfs_initial"],12),
        "os_interim":round(i["p"]/a["os_i_after_recycle"],12),
        "os_final":round(f["p"]/a["os_f_after_recycle"],12)},
    "os_interim_deaths_over_approx_planned_pct":100*i["events"]/d["final_os_planned_approx_events"],
    "os_interim_deaths_over_randomized_pct":100*i["events"]/n,
    "os_final_deaths_over_randomized_pct":100*f["events"]/n,
    "os_final_numerical_distance_from_approx_planned":d["final_os_planned_approx_events"]-f["events"],
    "difference_between_os_pfs_planned_events":k["fda_os_planned_events"]-k["fda_pfs_planned_events"],
    "os_difference_months_first":round(i["median_month"][0]-i["median_month"][1],6),
    "os_difference_months_final":round(f["median_month"][0]-f["median_month"][1],6),
    "non_serous_total_n":n-h["all_histology_counts_fda"][0],
    "without_prior_taxane_n":n-t["ever_prior_count"],
    "without_prior_taxane_pct":100*(n-t["ever_prior_count"])/n,
    "gocm_extra_comparator_labels":extra
}
print(json.dumps(out,ensure_ascii=False,indent=2))
