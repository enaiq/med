from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
c, a, f = (d[k] for k in ("cohort", "age", "followup"))
n = c["number_included"]
threshold = a["threshold_years"]
ranks = [n // 2, n // 2 + 1]
k = a["table_n_below"]
assert n > 0 and n % 2 == 0 and k >= ranks[1]
assert a["table_n_at_or_above"] + k == n
pct = lambda m: float((Decimal(100) * m / n).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
pcts = [pct(k), pct(a["table_n_at_or_above"])]
assert pcts == [a["table_pct_below"], a["table_pct_at_or_above"]]
printed = a["printed_median_years"]
continuous_interval = [printed - 0.5, min(printed + 0.5, float(threshold))]
assert printed == threshold
ordered = ("abstract", "result", "discussion")
deaths = [f[key]["death_count"] for key in ordered]
labels = [f[key]["cause_presentation"] for key in ordered]
survival = [f[key]["os_pct_at_5_and_10_years"] + [f[key]["median_pfs_years"]] for key in ordered[:2]]
assert deaths == [2, 2, 2] and survival[0] == survival[1]
r = {
    "flow": {
        "arithmetic_screened_minus_printed_exclusions": c["number_screened"] - sum(c["exclusions_counted"]),
        "printed_included": n,
        "adult_age_range_years": c["adult_age_range_years"],
    },
    "age": {
        "middle_ranks_one_based": ranks,
        "count_strictly_under_cutoff": k,
        "printed_class_percentages_reproduced_below_at_or_above": pcts,
        "necessary_continuous_median_upper_bound_strict": threshold,
        "integer_completed_year_median_upper_bound_inclusive": threshold - 1,
        "printed_median": printed,
        "integer_case_minimum_gap_years": printed - (threshold - 1),
        "continuous_same_threshold_and_nearest_integer_eligible_half_open_interval": continuous_interval,
    },
    "death_reporting": {
        "positions": list(ordered),
        "printed_counts": deaths,
        "printed_cause_roles": labels,
        "neighboring_os_at_5y_10y_and_median_pfs": survival,
    },
}
print(json.dumps(r, ensure_ascii=False, indent=2))
