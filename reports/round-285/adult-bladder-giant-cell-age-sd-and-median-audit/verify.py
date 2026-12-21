#!/usr/bin/env python3
"""Lower-bound a common sample's age spread with endpoint and mean allowances."""
import json
import math

# Nearest-integer display envelopes give the most favorable endpoints for
# each admissible mean: bring the displayed endpoints toward each other.
low_max, high_min = 65.5, 87.5
mean_min, mean_max = 73.5, 74.5
midpoint = (low_max + high_min) / 2
best_mean = min(max(midpoint, mean_min), mean_max)
ss_min = (low_max - best_mean) ** 2 + (high_min - best_mean) ** 2
largest_rounded_sd = 1.55  # permissive upper edge for 1.5
assert ss_min == 250.0

rows = []
for n in (21, 23):
    sample_lower = math.sqrt(ss_min / (n - 1))
    pop_lower = math.sqrt(ss_min / n)
    assert min(sample_lower, pop_lower) > largest_rounded_sd
    rows.append({
        "n": n,
        "role": "patients" if n == 21 else "more permissive count of reported cases",
        "ordinary_sample_sd_lower_years": round(sample_lower, 9),
        "ordinary_population_sd_lower_years": round(pop_lower, 9)
    })
print(json.dumps({
    "doi": "10.1007/s00428-024-03858-w",
    "printed_age": {"range_years": [65, 88], "mean_years": 74, "pm_value": 1.5, "median_years": 70},
    "integer_display_envelopes": {"mean": [mean_min, mean_max], "nearest_extrema": [low_max, high_min],
                                  "pm_upper_edge": largest_rounded_sd},
    "min_sum_of_extreme_squared_deviations": ss_min,
    "variance_bounds": rows,
    "disease_death_group": {"printed_count": 10, "patient_group_count": 21,
                            "printed_median_wordings_months": ["17 ± 5", "10"]},
}, indent=2))
