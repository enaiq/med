#!/usr/bin/env python3
"""Bayes transformation and print-value cross-reference, standard library."""
import json
from fractions import Fraction as F
from pathlib import Path
d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
r, s = d["abstract_and_results"], d["discussion"]
lr = F(r["negative_likelihood_ratio"])
lo, hi = map(F, r["negative_likelihood_ratio_95_CI"])
claimed = F(s["claimed_probability_after_negative"])

def negative_post(p, likelihood_ratio):
    return likelihood_ratio*p / (1-p + likelihood_ratio*p)

def pct(x):
    return round(float(100*x), 8)

required_p = claimed / (claimed + lr*(1-claimed))
assert negative_post(required_p, lr) == claimed
p = [F(x) for x in d["hypothetical_pretest_probabilities"]]
dif = F(s["G3_sensitivity_pct"]) - F(r["G3_sensitivity_pct"])
assert F(r["ge_T2_stage_sensitivity_pct"]) == F(s["G3_sensitivity_pct"])
assert all(r[k]==s[k] for k in ("G1_sensitivity_pct","G2_sensitivity_pct"))
out = {
    "pretest_pct_required_for_stated_posterior":pct(required_p),
    "posttest_negative_pct_from_hypothetical_pretest": [
        {"pretest_pct":pct(x),"with_reported_lr":pct(negative_post(x,lr)),
         "with_published_lr_range": [pct(negative_post(x,y)) for y in (lo,hi)]}
        for x in p
    ],
    "stage_ge_T2_pct_in_results":float(r["ge_T2_stage_sensitivity_pct"]),
    "G3_pct_in_abstract_results":float(r["G3_sensitivity_pct"]),
    "G3_pct_in_discussion":float(s["G3_sensitivity_pct"]),
    "G3_discussion_minus_results_percentage_points":float(dif),
    "pairing_sensitivity_specificity_only_descriptive_lr":float((1-F(r["sensitivity"]))/F(r["specificity"]))
}
print(json.dumps(out,indent=2,sort_keys=True))
