"""Aggregate-only check of Ganzhou paper's displayed follow-up means."""
import json
from fractions import Fraction as F

pc_n, rc_n = 9, 11
total = pc_n + rc_n
pc, rc, reported = F(12), F(23), F(27)
eps = F(1, 2)  # month, nearest integer display allowance
weighted = F(pc_n * pc + rc_n * rc, total)
conservative_interval = [weighted - eps, weighted + eps]
full_reported_interval = [reported - eps, reported + eps]
min_gap = full_reported_interval[0] - conservative_interval[1]
assert total == 20 and weighted == F(361, 20) and min_gap == F(159, 20)
assert full_reported_interval[0] > max(pc, rc) + eps

print(json.dumps({
    "adult_age_range_years_in_results": [44, 82],
    "total_n": total,
    "subgroup_n_pc_rc": [pc_n, rc_n],
    "published_follow_up_range_months_abstract_methods": [4, 60],
    "published_means_months": {"overall": int(reported), "pc": int(pc), "rc": int(rc)},
    "weighted_mean_months": float(weighted),
    "weighted_mean_conservative_interval_months": [float(x) for x in conservative_interval],
    "overall_printed_mean_conservative_interval_months": [float(x) for x in full_reported_interval],
    "minimum_interval_gap_months": float(min_gap),
}, indent=2))
