#!/usr/bin/env python3
"""Offline checks of published aggregate fields. No network or individual records."""
from datetime import date
from fractions import Fraction
import json
from math import erfc, log, sqrt
from pathlib import Path

p = Path(__file__).resolve().parent
d = json.loads((p / "source-values.json").read_text(encoding="utf-8"))
r, g, v, c, h, s = (d[key] for key in (
    "regimen", "design", "versions", "trial_counts", "pilot_sources", "polem"
))
def pct(x, n):
    return round(100 * x / n, 9)
def pct_vector(num, den):
    return [pct(x, n) for x, n in zip(num, den)]
def log_wald_z(lo, hi):
    # z of CI midpoint on log scale; monotone in both printed endpoints.
    return 1.959963984540054 * (-log(lo) - log(hi)) / (log(hi) - log(lo))
def log_wald_two_tail(z):
    return erfc(z / sqrt(2))
def round_pp(x):
    return round(x, 9)

total = g["planned_total_events"]
first, second = [Fraction(str(x)) * total for x in g["interim_information_fractions"]]
n = g["allocations"]
evt = g["paper_dfs_event_counts"]
assert sum(evt) == g["paper_updated_events"] and evt == v["fda"]["dfs_event_counts"]
assert n == [sum(arm) for arm in zip(c["central_dmmr"], c["central_nondeficient"],
                                     c["central_inconclusive"], c["central_missing"])]
safety = pct_vector(c["grade_3_4_ae_counts"], c["treated"])
assert [round(q, 1) for q in safety] == c["grade_3_4_ae_printed_percent"]
assert v["nci_register"]["results_exact_p"] == v["author_manuscript"]["results_exact_p"]
assert v["cjcr"]["dfs_3y"] == v["published"]["dfs_3y"]
assert v["cjcr"]["p_display"] == v["early"]["p_display"] == v["author_manuscript"]["abstract_p_display"]
assert r["planned_combo_months"] + r["planned_mono_months"] == r["planned_total_months"]

# Rounding intervals from the two published CI limits alone;
# conservative outer envelope for an ordinary two-sided symmetric log-Wald statistic.
lo, hi = v["published"]["ci"]
z_min, z_max = log_wald_z(lo - .005, hi + .005), log_wald_z(lo + .005, hi - .005)
p_min, p_max = log_wald_two_tail(z_max), log_wald_two_tail(z_min)
registered = v["nci_register"]["results_exact_p"]
assert .0001 < p_min < registered < p_max
q = 100 - v["published"]["dfs_3y"][0]
u = 100 - v["published"]["dfs_3y"][1]
central_read = [j - k for j, k in zip(n, c["central_missing"])]
report = {
    "duration_months": {"nominal_combination": r["planned_combo_months"],
        "nominal_trial_monotherapy": r["planned_mono_months"], "trial_total": r["planned_total_months"],
        "consensus_literal_total": r["planned_combo_months"] + r["consensus_later_mono_months"],
        "additional_months_if_literal": r["consensus_later_mono_months"] - r["planned_mono_months"]},
    "planned_interim_events_before_rounding": [float(first), float(second)],
    "presentation_and_article_information_percent_of_plan": [pct(g["second_reported_events"],total),
        pct(g["paper_updated_events"], total)],
    "difference_in_event_count_from_165_at_second_interim": total-g["second_reported_events"],
    "three_year_DFS_arm_gap_pp": {
        "meeting": round_pp(v["early"]["dfs_3y"][0] - v["early"]["dfs_3y"][1]),
        "paper": round_pp(v["published"]["dfs_3y"][0] - v["published"]["dfs_3y"][1]),
        "niche2_vs_atomic_cross_trial_only": round_pp(h["niche2_dfs_3y_percent"]-v["published"]["dfs_3y"][0])},
    "published_KM_event_risk_percent": [round_pp(q),round_pp(u)],
    "published_KM_fixed_time_relative_risk_reduction_percent": round_pp(100*(1-q/u)),
    "wald_two_sided_outer_envelope_conditional": [round(p_min, 11),round(p_max,11)],
    "twice_FDA_rounded_one_sided_vs_registered": [2*v["fda"]["p_1_sided"], registered],
    "DFS_crude_events_percent_not_KM": pct_vector(evt, n),
    "randomized_total": sum(n), "treated_total":sum(c["treated"]),
    "grade_3_4_ae_percent": safety,
    "local_vs_central_technical_denominators": {
        "local_enrolled":sum(n), "centrally_read":sum(central_read),
        "centrally_dmmr":sum(c["central_dmmr"]), "central_dmmr_percent_of_read":pct(sum(c["central_dmmr"]),sum(central_read))},
    "source_pilot_percent_checks": {"Le_irORR":[pct(*x) for x in h["le_irorr"]],
       "Le_20week_irPFS":[pct(*x) for x in h["le_20w_irpfs"]], "KEYNOTE177_PFS_months":h["kn177_pfs_months"]},
    "polem_registry_update_to_cn_publication_days":
       (date.fromisoformat(s["cn_consensus_online"]) - date.fromisoformat(s["registry_last_change"])).days
}
print(json.dumps(report, ensure_ascii=False, sort_keys=True, indent=2))
