from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
g, f = data["cohort"], data["print"]
n, deaths, surviving = g["total"], g["death_count"], g["survivor_count"]
assert n == deaths + surviving == sum(g["pathology_count"].values())
assert surviving % 2 == 1 and f["results_survivors"]["group_n"] == surviving
observed_to_anchor_min = (surviving + 1) // 2
possible_prior_censoring = surviving - observed_to_anchor_min
lower_bound = Fraction(observed_to_anchor_min, observed_to_anchor_min + deaths)
enumeration_min = Fraction(1)
count = 0
for event_steps in range(deaths + 1):
    for censor_steps in range(possible_prior_censoring + 1):
        length = event_steps + censor_steps
        for event_positions in combinations(range(length), event_steps):
            survival = Fraction(1)
            events = set(event_positions)
            risk = n
            for i in range(length):
                if i in events:
                    survival *= Fraction(risk - 1, risk)
                risk -= 1
            enumeration_min = min(enumeration_min, survival)
            count += 1
assert enumeration_min == lower_bound
assert lower_bound > Fraction(1,2)
assert all(x["median_months"] == 24 and x["range_months"] == [1,117] for x in f.values())
out = {
    "paper_roles": f,
    "cohort": {
        "all_histologies_n": n, "death_count": deaths, "surviving_count": surviving,
        "malt_is_pathology_count_only": g["pathology_count"]["malt"],
    },
    "same_clock_full_unweighted_no_late_entry_km": {
        "at_least_survivor_observations_reaching_anchor": observed_to_anchor_min,
        "maximum_earlier_survivor_censors": possible_prior_censoring,
        "unweighted_no_late_entry_lower_bound": str(lower_bound),
        "lower_bound_percent": float(100 * lower_bound),
        "gap_above_median_threshold_percentage_points": float(100 * (lower_bound - Fraction(1,2))),
        "logic_orders_checked_not_patient_records": count,
        "enumeration_minimum": str(enumeration_min),
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
