#!/usr/bin/env python3
"""Reproduce publication discrepancies from aggregate counts, offline."""

import json
from decimal import Decimal
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
j = a["jiang_binary"]
n = j["n_by_histology"]
ngrp = len(n)
posg = j["roc_positive_groups"]
negg = [i for i in range(ngrp) if i not in posg]
np = sum(n[i] for i in posg)
nn = sum(n[i] for i in negg)
N = sum(n)

summary = {}
for name, row in j["features"].items():
    yes = row["yes_by_histology"]
    assert all(0 <= k <= m for k, m in zip(yes, n))
    tp = sum(yes[i] for i in posg)
    tn = sum(n[i] - yes[i] for i in negg)
    auc = (F(tp, np) + F(tn, nn)) / 2
    preval = F(sum(yes), N)
    between = sum(F(ni, N) * (F(ki, ni) - preval)**2 for ni, ki in zip(n, yes))
    max_abs_r = sqrt(float(between / (preval * (1 - preval))))
    summary[name] = {
        "tp_and_tn": [tp, tn],
        "published_auc": row["printed_auc"],
        "binary_auc_as_fraction": str(auc),
        "binary_auc": round(float(auc), 10),
        "reversed_binary_auc": round(float(1-auc), 10),
        "auc_matches_published_to_three_decimals": round(float(auc),3) == row["printed_auc"],
        "printed_r": row["printed_r"],
        "max_abs_ordinary_pearson_r": round(max_abs_r, 10),
        "abs_r_within_bound": abs(row["printed_r"]) <= max_abs_r,
    }

assert [k for k,r in summary.items() if not r["auc_matches_published_to_three_decimals"]] == ["surrounding_invasion"]
assert [k for k,r in summary.items() if not r["abs_r_within_bound"]] == ["capsule","surrounding_invasion"]

o = a["ohira_age_and_positive_control"]
m = o["counts"]
assert sum(m) == o["total_n"]
def display(x):
    d = Decimal(x)
    return F(d), F(Decimal(10) ** d.as_tuple().exponent) / 2
arms = [display(x) for x in o["group_means_as_printed"]]
pooled, pwm = display(o["total_mean_as_printed"])
def weighted(x):
    return sum(k*v for k,v in zip(m,x))/sum(m)
mean = weighted([k for k, h in arms])
lo = weighted([k-h for k, h in arms])
hi = weighted([k+h for k, h in arms])
assert lo > pooled + pwm

def exact_rate_count(n, pct):
    return [m for m in range(n+1) if F(100*m,n) == F(str(pct))]
r = o["adjusted_workpoint"]
adj_tp=exact_rate_count(r["pathology_positive"],r["sensitivity_pct"])
adj_tn=exact_rate_count(r["pathology_negative"],r["specificity_pct"])
assert adj_tp == [10] and adj_tn == [45]
t = a["guo_li_cohort_context"]
assert t["liu_pathologic_carcinoma"] + t["liu_pathologic_invasive_thymoma"] == t["liu_ct_selected_n"]
print(json.dumps({
    "jiang_same_binary_empirical_auc": summary,
    "jiang_reference_negative_positive": [nn,np],
    "ohira_adult_study": {
        "valid_disjoint_group_sizes": m,
        "pooled_mean_from_printed_groups": round(float(mean), 10),
        "pooled_mean_allowed_closed_interval": [round(float(lo),10),round(float(hi),10)],
        "total_printed_mean_allowed_closed_interval": [float(pooled-pwm),float(pooled+pwm)],
        "age_range_years": o["range_in_years"],
        "adjusted_working_point_check":{"tp":adj_tp[0],"tn":adj_tn[0]}
    },
    "guo_li_distinct_denominator_context": t
}, ensure_ascii=False, sort_keys=True, indent=2))
