"""Reproduce publicly published aggregate counts and printed differences."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from pathlib import Path

data = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
a, z = data["same_adult_group"], data["age_label_paper"]

def pct(ratio, places):
    value = Decimal(100 * ratio.numerator) / Decimal(ratio.denominator)
    return str(value.quantize(Decimal(places), rounding=ROUND_HALF_UP))

n, sub, early_n, early_sub = (a[k] for k in ("n", "eli_n", "all_early_n", "eli_early_n"))
complement_n = n - sub
early_complement = early_n - early_sub
assert 0 <= early_complement <= complement_n == a["complement_n_printed"]
assert early_n + a["all_other_stage_n"] == n == sum(a["primary_location_counts"])
u, v, w = Fraction(early_sub, sub), Fraction(early_n, n), Fraction(early_complement, complement_n)
assert Fraction(sub, n)*u + Fraction(complement_n, n)*w == v
assert v-u == Fraction(complement_n, n)*(w-u)
assert z["n"] == sum(z["sex_counts"]) == sum(z["stage_counts"])
result = {
    "adult_nested_and_complementary": {
        "adult_n": n,
        "published_subgroup_fraction": f"{early_sub}/{sub}",
        "published_subgroup_pct_1dp": a["early_eli_print_pct"],
        "recalculated_subgroup_pct_6dp": pct(u, "0.000001"),
        "published_whole_group_fraction": f"{early_n}/{n}",
        "published_whole_group_pct_1dp": a["early_all_print_pct"],
        "recalculated_whole_group_pct_6dp": pct(v, "0.000001"),
        "recalculated_derived_complement_fraction": f"{early_complement}/{complement_n}",
        "recalculated_derived_complement_pct_6dp": pct(w, "0.000001"),
        "whole_minus_subgroup_percentage_points_exact": str(100*(v-u)),
        "whole_minus_subgroup_percentage_points_1dp": pct(v-u, "0.1"),
        "complement_minus_subgroup_percentage_points_exact": str(100*(w-u)),
        "complement_minus_subgroup_percentage_points_1dp": pct(w-u, "0.1"),
        "stage_counts_sum": early_n + a["all_other_stage_n"],
        "location_counts_sum": sum(a["primary_location_counts"]),
    },
    "mixed_age_labels": {
        **z,
        "printed_medians_gap_years": abs(z["text_results_median_years"] - z["table_1_median_years"]),
        "sex_counts_sum": sum(z["sex_counts"]),
        "stage_counts_sum": sum(z["stage_counts"]),
    },
}
print(json.dumps(result, ensure_ascii=False, indent=2))
