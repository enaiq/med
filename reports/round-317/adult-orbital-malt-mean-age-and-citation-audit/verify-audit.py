from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
d, s = a["domestic"], a["citation"]
r, q = Decimal(d["mean_age_result"]), Decimal(d["mean_age_discussion"])
half = Decimal("0.05")
assert r > q
pcts = [str((Decimal(100) * j / d["cohort_total"]).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)) for j in d["sex_counts_as_printed"]]
assert list(map(float, pcts)) == d["sex_percent_as_printed"]
t, z = d["quoted_survival"], s["emzl_survival"]
assert (t["horizon_years"], t["percent"]) == (z["horizon_years"], z["percent"])
share = Decimal(100) * s["emzl_baseline_n"] / s["all_orbital_histologies_n"]
assert share.quantize(Decimal("1"), rounding=ROUND_HALF_UP) == s["emzl_baseline_percent_print"]
out = {
    "domestic_group_controls": {
        "total": d["cohort_total"], "primary_plus_relapsed_printed_labels": sum(d["published_primary_and_relapsed_labels"]),
        "sex_counts_sum": sum(d["sex_counts_as_printed"]), "sex_percentages": pcts,
    },
    "age": {
        "printed_mean_years_result_discussion": [str(r), str(q)],
        "absolute_difference_printed_years": str(r - q),
        "nearest_tenth_compatible_intervals_half_open": [[str(x-half), str(x+half)] for x in (r,q)],
        "nearest_tenth_interval_separation_infimum_years": str((r-half)-(q+half)),
    },
    "citation": {
        "domestic_quoted_label": t["term_zh"], "cited_original_label": z["term_en"],
        "same_printed_horizon_years": t["horizon_years"], "same_printed_percentage": t["percent"],
        "cited_all_histologies_n": s["all_orbital_histologies_n"],
        "cited_emzl_baseline_n": s["emzl_baseline_n"],
        "cited_emzl_baseline_pct": str(share.quantize(Decimal("0.000001"), rounding=ROUND_HALF_UP)),
        "cited_fl_same_horizon_dss_pct": s["fl_dss_year_10_pct"],
    },
}
print(json.dumps(out, ensure_ascii=False, indent=2))
