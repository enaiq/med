#!/usr/bin/env python3
"""Independent checks of public REGOSARC aggregate fields and conditional Wald math."""
import json
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

d = (INPUT if "INPUT" in globals() else
     json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")))
a, b = d["adult_first"], d["adult_fifth"]
m = d["conditional_math"]
z = NormalDist().inv_cdf((1.0 + m["ci_level"]) / 2.0)
r = m["rounding_halfwidth"]
assert a["eligibility_age_min"] == 18 and b["early_observed_age_range"][0] > 18
assert sum(b["randomized"]) == 37
assert a["lms"]["first_abstract_ci95"] == a["lms"]["nma_table_ci95"]
assert b["final_pfs_author_p"] == b["final_pfs_consensus_p"]
assert b["final_os_author_abstract_p"] == b["final_os_consensus_p"]

def log_se(lo, hi):
    return log(hi/lo) / (2*z)

def two_tail(x):
    return erfc(x / sqrt(2))

h, (lo, hi) = b["final_os_adjusted_hr"], b["final_os_ci95"]
os_se = log_se(lo, hi)
p = two_tail(abs(log(h)) / os_se)
# Conservative rectangular envelope for independent display rounding; imposing
# common CI centering can only narrow the bounded set.
p_min = two_tail(abs(log(h-r))/log_se(lo+r, hi-r))
p_max = two_tail(abs(log(h+r))/log_se(lo-r, hi+r))
assert p_min <= p <= p_max
assert b["final_os_author_abstract_p"] < p_min < b["final_os_penel_review_p"] < p_max

lms = a["lms"]
lo1, hi1 = lms["first_abstract_ci95"]
lo2, hi2 = lms["penel_review_ci95"]
min_first_center = sqrt((lo1-r)*(hi1-r))
assert min_first_center > lms["hr"]+r
min_other_center = sqrt((lo2-r)*(hi2-r))
max_other_center = sqrt((lo2+r)*(hi2+r))
assert min_other_center < lms["hr"]+r and max_other_center > lms["hr"]-r
s1, s2 = log_se(lo1, hi1), log_se(lo2, hi2)
print(f"Fifth randomized: {b['randomized']} -> {sum(b['randomized'])}; observed age {b['early_observed_age_range']}")
print(f"Fifth final OS conditional SE: {os_se:.8f}; P: {p:.8f}; display envelope: [{p_min:.8f}, {p_max:.8f}]")
print(f"LMS geometric centers: {sqrt(lo1*hi1):.8f}, {sqrt(lo2*hi2):.8f}")
print(f"LMS interval-conditioned SEs: {s1:.8f}, {s2:.8f}; inverse-variance weight ratio: {(s2/s1)**2:.8f}")
