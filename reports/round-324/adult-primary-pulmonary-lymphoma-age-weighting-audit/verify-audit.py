"""Reproduce group-level printed-age arithmetic without individual data."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))["cohort"]
groups, n = x["subgroups"], x["n"]
assert n == sum(g["n"] for g in groups) == sum(x["gender_counts"])
assert x["age_min_years"] >= 18
dec = Decimal(1).scaleb(-x["printed_decimal_places"])
half = dec / 2
m = Decimal(x["total_print_years"])
means = [Decimal(g["mean_print_years"]) for g in groups]
weighted = sum(v * g["n"] for g, v in zip(groups, means)) / n
equal_group = sum(means) / len(means)
weighted_lo, weighted_hi = weighted - half, weighted + half
total_lo, total_hi = m - half, m + half
checks = {}
for g in groups:
    shown_pct = (Decimal(100) * g["n"] / n).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
    checks[g["label"]] = {"n": g["n"], "derived_pct": str(shown_pct), "matches_print": shown_pct == Decimal(g["pct_print"])}
out = {
    "adult_total_n": n,
    "adult_age_range_years": [x["age_min_years"], x["age_max_years"]],
    "composition_checks": checks,
    "weighted_mean_from_printed_years": str(weighted),
    "weighted_mean_reprinted_two_decimals": str(weighted.quantize(dec, rounding=ROUND_HALF_UP)),
    "printed_total_value_years": str(m),
    "difference_weighted_minus_printed_years": str(weighted-m),
    "weighted_rounding_enclosure_years": [str(weighted_lo), str(weighted_hi)],
    "total_rounding_enclosure_years": [str(total_lo), str(total_hi)],
    "minimum_gap_between_conservative_enclosures_years": str(max(Decimal(0), weighted_lo-total_hi, total_lo-weighted_hi)),
    "equal_group_average_of_printed_values_years": str(equal_group),
    "equal_group_average_matches_printed_total": equal_group == m,
    "print_locations_as_mean": x["declared_mean_locations"],
    "print_locations_as_median": x["declared_median_locations"],
}
print(json.dumps(out, ensure_ascii=False, indent=2))
