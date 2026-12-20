#!/usr/bin/env python3
"""Recalculate public aggregate checks; standard library only, no network."""
from fractions import Fraction as F
from pathlib import Path
import json

p = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
r = p["resort"]
a = p["ardeshna"]
m = r["meeting_2021"]
e, k, cut = (m["n_enrolled_fl_text"], m["n_responders_randomized_text"], m["responders_pct_text"])
lo, hi = F(2 * cut - 1, 2), F(2 * cut + 1, 2)
assert lo > 0
den_hi = (100 * k / lo).__floor__()
d = [n for n in range(k, den_hi + 1) if lo <= F(100 * k, n) < hi]
numerator_candidates = [x for x in range(e + 1) if lo <= F(100 * x, e) < hi]
d_prior = r["prior_asco_transmission"]["fl_initial_treated_n"]
rnd_new = r["followup_2024"]["n_responders_randomized_text"]
r_original, r_conf = (r["original_2014"], r["meeting_2021"])
control = p["positive_control"]
a_final = a["mature_2025"]
a_first = a["original_2014"]
out = {
    "RESORT": {
        "Arm order": r_conf["by_arm"],
        "Meeting arm-count sum": sum(m["arm_n"]),
        "Meeting printed percent": cut,
        "Meeting percent from stated enrollment and responders": float(F(100 * k, e)),
        "Exact percent from stated counts": str(F(100 * k, e)),
        "Compatible denominators with the printed numerator and rounded percent": d,
        "Compatible numerators with the printed denominator and rounded percent": numerator_candidates,
        "Earlier public denominator comparator": d_prior,
        "Earlier published comparator crude rate": float(F(100 * k, d_prior)),
        "Above are candidates, not a selected source denominator": True,
        "Difference between late and first printed randomization counts": rnd_new - r_original["n_randomized"],
        "Earliest published primary medians minus the values reported retrospectively (years)": [
            str(F(x) - F(y)) for x, y in zip(r_original["median_TTF_years"], r_conf["initial_print_median_TTF_years"])
        ],
        "Seven-year first-cytotoxic endpoint matches across two records": r_conf["free_from_first_cytotoxic_7y_pct"] == r["followup_2024"]["free_from_first_cytotoxic_7y_pct"],
        "Non-FL companion cohort stratum sum": sum(r["non_fl_companion_2016"][k] for k in ["n_SLL", "n_MZL", "n_unclassified"]),
    },
    "Ardeshna": {
        "Early two arms": a_first["group_n_pair"],
        "Early reported induction group": a_first["separate_induction_reported_n"],
        "Mature arm-count sum": sum(a_final["group_n"]),
        "Mature published analysis n": a_final["reported_n"],
        "Chinese and 2014 printed three-year observation proportions match": (
            p["china"]["c2023"]["watch_no_initial_therapy_3y_pct"] == a_first["no_new_treatment_3y_pct"][0]
        ),
    },
    "Independent control": {
        "Early-stage cohort stratum sum": sum(control["stage_n"]),
        "Exact percent from 27/43": str(F(100 * control["n_without_therapy_at_followup"], control["n_total"])),
        "Percent from 27/43": float(F(100 * control["n_without_therapy_at_followup"], control["n_total"])),
    }
}
assert d == [405, 406, 407, 408, 409]
assert numerator_candidates == [271, 272, 273, 274]
assert out["RESORT"]["Meeting arm-count sum"] == r_original["n_randomized"] == k
assert out["RESORT"]["Seven-year first-cytotoxic endpoint matches across two records"]
assert out["Ardeshna"]["Mature arm-count sum"] == a_final["reported_n"]
print(json.dumps(out, ensure_ascii=False, indent=2))
