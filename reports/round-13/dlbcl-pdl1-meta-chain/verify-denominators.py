"""Recompute source-cohort accounting and a between-subgroup comparison."""
import json
import math
from pathlib import Path

base = Path(__file__).resolve().parent
q = json.loads((base / "results.json").read_text())["Qiu_Table1_to_Table2_subgroup_validation"]
g = q["subgroup_results"]
a, b = (g[k]["DL_or_fixed_if_tau_zero"] for k in ("≥ 0.3", "<0.3"))
assert not set(g["≥ 0.3"]["included_studies"]).intersection(g["<0.3"]["included_studies"])
crit = 1.959963984540054
def se(d):
    return (math.log(d["CI"][1]) - math.log(d["CI"][0])) / (2*crit)
delta = math.log(a["pooled_HR"] / b["pooled_HR"])
sigma = math.hypot(se(a), se(b))
other = {"Xing":86,"Dong":100,"Fang":74,"Kwon":126,"Hu":204}
report = {
    "specimen_counts": {"kiyasu_tumor_positive": 132, "kiyasu_specimens": 1253,
        "tumor_positive_pct": 100*132/1253, "kiyasu_microenvironment_positive_among_tumor_negative": 172,
        "zhao_and_zeng_printed_positive": 461, "zhao_and_zeng_positive_pct": 100*461/1253,
        "positive_count_difference": 461-132, "distinct_positive_categories_combined": 132+172},
    "survival_denominators": {"other_studies": other, "kiyasu_available_clinical_followup": 273,
        "using_kiyasu_clinical_followup": sum(other.values())+273, "using_kiyasu_tissue_specimens": sum(other.values())+1253,
        "zeng_results": 863, "zeng_table_2": 1842},
    "threshold_comparison": {"higher_cutoff_pooled_HR": a["pooled_HR"], "lower_cutoff_pooled_HR": b["pooled_HR"],
        "se_log_higher": se(a), "se_log_lower": se(b), "higher_over_lower_HR": math.exp(delta),
        "approx_95_ci": [math.exp(delta-crit*sigma),math.exp(delta+crit*sigma)],
        "approx_two_sided_p": math.erfc(abs(delta/sigma)/math.sqrt(2))}
}
print(json.dumps(report, indent=2, ensure_ascii=False))
