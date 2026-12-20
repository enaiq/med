"""R191: offline use of reported aggregate data from two trials."""
from datetime import date
from math import comb, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist
import json

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
jgdg = data["data"]["jgdg"]
announce = data["data"]["announce"]
nma = data["data"]["china_nma"]

def fisher(a, n, b, m):
    event_total = a + b
    weights = {x: comb(n, x) * comb(m, event_total - x)
               for x in range(max(0, event_total - m), min(n, event_total) + 1)}
    return sum(w for w in weights.values() if w <= weights[a]) / sum(weights.values())

def displayed_pct(ns, denominators):
    return [round(a / n * 100, 8) for a, n in zip(ns, denominators)]

def two_row_replication(rows):
    z = NormalDist().inv_cdf(0.975)
    ln_hr = [log(row[0]) for row in rows]
    se = [log(upper / lower) / (2 * z) for _, lower, upper in rows]
    weight = [1 / s**2 for s in se]
    total = sum(weight)
    mean = sum(w * t for w, t in zip(weight, ln_hr)) / total
    sem = 1 / sqrt(total)
    return {
        "fixed_log_inverse_variance_hr": exp(mean),
        "ci95": [exp(mean-z*sem), exp(mean+z*sem)],
        "phase3_weight_pct": 100 * weight[1] / total,
        "q_for_two_descriptive_inputs": sum(w * (t-mean)**2 for w, t in zip(weight, ln_hr))
    }

assessments = {}
n, m = jgdg["randomized"]
for name in ("investigator", "independent"):
    row = jgdg[name]
    a, b = row["orr"]
    fisher_p = fisher(a, n, b, m)
    assert round(fisher_p, 4) == row["fisher_p"]
    dcr = [a+s for a, s in zip(row["orr"], row["stable"])]
    assessments[name] = {"orr": row["orr"], "orr_pct": displayed_pct(row["orr"], (n, m)),
                         "dcr": dcr, "dcr_pct": displayed_pct(dcr, (n, m)),
                         "fisher_two_sided": fisher_p, "source_cmh": row["cmh_p"]}
assert assessments["independent"]["orr"] == nma["table1_jgdg_orr"]
assert assessments["independent"]["dcr"] == nma["table1_jgdg_dcr"]
assert nma["table1_jgdg_pfs_median"] == jgdg["investigator"]["pfs_median"]
assert assessments["investigator"]["dcr"] == [51, 42]
assert jgdg["catsalut_independent_p"] == jgdg["independent"]["unstratified_p"]
assert jgdg["catsalut_independent_p"] != jgdg["independent"]["stratified_p"]

l, u = jgdg["printed_early_independent_ci"]
p, lo, hi = jgdg["independent"]["pfs_hr"]
old_max = sqrt((l + 0.005) * (u + 0.005))
correct_min = sqrt((lo - 0.0005) * (hi - 0.0005))
correct_max = sqrt((lo + 0.0005) * (hi + 0.0005))
assert old_max < p - 0.0005
assert max(p-0.0005, correct_min) < min(p+0.0005, correct_max)

meeting = two_row_replication([jgdg["investigator"]["pfs_hr"], announce["meeting_pfs_hr"]])
precise = two_row_replication([jgdg["investigator"]["pfs_hr"], announce["mhra_pfs_hr"]])
assert 1 < meeting["fixed_log_inverse_variance_hr"] < 1.2
assert meeting["ci95"][0] < 1 < meeting["ci95"][1]
assert precise["ci95"][0] < 1 < precise["ci95"][1]
assert sum(jgdg["treated"]) == 129 and n + m == 133
assert sum(announce["safety"]) == 506 and sum(announce["randomized"]) == 509
search_date = date.fromisoformat(nma["search_date"])
window = search_date.replace(year=search_date.year - 5)
asco_print = date(2019, 6, 20)
assert asco_print < window

out = {
    "JGDG_assessments": assessments,
    "JGDG_randomized_minus_actual_by_arm": [a-b for a,b in zip(jgdg["randomized"], jgdg["treated"])],
    "JGDG_wald_center": {
        "early_print_center": sqrt(l*u), "early_print_rounding_center_upper": old_max,
        "EMA_print_center": sqrt(lo*hi), "EMA_print_rounding_center_bounds": [correct_min, correct_max]
    },
    "ANNOUNCE_randomized_minus_safety": [a-b for a,b in zip(announce["randomized"], announce["safety"])],
    "illustrative_not_network": {"using_ASCO": meeting, "using_MHRA": precise},
    "strict_five_year_cutoff": {"date": window.isoformat(),
                               "ASCO_print_precedes_by_days": (window-asco_print).days}
}
print(json.dumps(out, indent=2, ensure_ascii=False))
