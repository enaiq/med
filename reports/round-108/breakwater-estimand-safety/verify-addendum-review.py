#!/usr/bin/env python3
"""Model-based binary Cox event-information bound for the two copied intervals."""
import math
from statistics import NormalDist

# Printed data: NEJM Figures 1B/2B and Results; Cancer Innovation §2.2.
d = {
    "data": [
        {"endpoint": "BICR-PFS", "events": [122, 132],
         "review_ci": [0.44, 0.65], "source_ci": [0.407, 0.677],
         "figure_ci": [0.41, 0.68], "min_events_even_if_rounding": 367},
        {"endpoint": "OS", "events": [94, 148],
         "review_ci": [0.39, 0.61], "source_ci": [0.375, 0.632],
         "figure_ci": [0.38, 0.63], "min_events_even_if_rounding": 281},
    ],
    "rounded_display_halfstep": 0.005,
    "recruitment": {
        "review_trial_n": 236, "random_B": 236, "random_C": 243, "random_A": 158,
        "bevacizumab_under_C": 197, "C_options": ["mFOLFOX6", "FOLFOXIRI", "CAPOX"],
    },
    "China": {"denominator": [36, 42]},
}
z = NormalDist().inv_cdf(0.975)
eps = d["rounded_display_halfstep"]


def from_wald(lo, hi):
    return math.log(hi / lo) / (2 * z)


for o in d["data"]:
    n = sum(o["events"])
    lo, hi = o["review_ci"]
    true_lo, true_hi = o["source_ci"]
    rounded = (lo - eps, hi + eps)
    worst_se = from_wald(*rounded)
    real_se = from_wald(true_lo, true_hi)
    min_se = 2 / math.sqrt(n)
    required_n = math.ceil(4 / worst_se**2)
    rel_width = from_wald(lo, hi) / real_se
    assert real_se >= min_se > worst_se
    assert [round(x, 2) for x in o["source_ci"]] == o["figure_ci"]
    assert required_n == o["min_events_even_if_rounding"] > n
    print(f"{o['endpoint']}: events={n}, min_SE={min_se:.9f}, max_review_SE={worst_se:.9f}, "
          f"min_events={required_n}, original_SE={real_se:.9f}, "
          f"relative_printed_width={rel_width:.6f}, widest_rounding={rounded}")

k = d["recruitment"]
assert k["review_trial_n"] == k["random_B"]
assert k["random_B"] + k["random_C"] == 479
assert k["random_B"] + k["random_C"] + k["random_A"] == 637
assert d["China"]["denominator"] == [36, 42]
assert sum(d["China"]["denominator"]) == 78
assert len(k["C_options"]) == 3
print(f"Control bevacizumab actually received: {k['bevacizumab_under_C']}/{k['random_C']}"
      f"={100 * k['bevacizumab_under_C']/k['random_C']:.2f}%; subgroup China n=78.")
