"""Verify the publicly reported aggregate denominators and display arithmetic."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

x = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
b, f, control = (x[k] for k in ("baseline", "b_symptoms", "adjacent_same_transformed_column"))
one = Decimal("0.1")

def perc(n, d, precision=one):
    return (Decimal(100)*n/d).quantize(precision, rounding=ROUND_HALF_UP)

n, nt, tr = (b[k] for k in ("total", "non_transformed", "transformed"))
k, k0, k1 = (f[j] for j in ("total_positive", "non_transformed_positive", "transformed_positive"))
printed = Decimal(f["transformed_pct_print"])
assert nt + tr == n and k0 + k1 == k and b["transformed_histology_count"] == tr
derived = perc(k1, tr)
alternative = perc(k1, k)
low, high = (printed - one/2)*tr/100, (printed + one/2)*tr/100
out = {
    "cohort_total_and_composition": [n, nt, tr],
    "adult_transformed_age_range_years": b["transformed_age_range_years"],
    "b_symptom_positive_counts": [k, k0, k1],
    "transformed_column": {
        "printed_value_pct": str(printed),
        "same_printed_column_pct_6dp": str(perc(k1, tr, Decimal("0.000001"))),
        "same_printed_column_pct_1dp": str(derived),
        "difference_between_displayed_values_percentage_points": str(derived-printed),
        "required_numerator_enclosure_for_print_under_same_12": [str(low), str(high)],
        "accepted_integer_numerators_for_print_under_same_12": [v for v in range(tr+1) if perc(v, tr) == printed],
        "same_row_positive_total_as_alternative_numeric_denominator": k,
        "alternative_pct_1dp": str(alternative),
        "alternative_matches_print": alternative == printed,
    },
    "positive_controls": {
        "total_row_cell_pct": str(perc(k, n)),
        "non_transformed_row_cell_pct": str(perc(k0, nt)),
        "adjacent_transformed_row_pct": str(perc(control["count"], tr)),
        "total_row_cell_matches_print": perc(k,n) == Decimal(f["total_pct_print"]),
        "non_transformed_row_cell_matches_print": perc(k0,nt) == Decimal(f["non_transformed_pct_print"]),
        "adjacent_transformed_cell_matches_print": perc(control["count"],tr) == Decimal(control["pct_print"]),
        "crude_transformation_pct_from_published_counts": str(perc(tr,n)),
        "distinct_printed_five_year_cumulative_transformation_pct": b["print_5yr_cumulative_transformation_pct"],
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
