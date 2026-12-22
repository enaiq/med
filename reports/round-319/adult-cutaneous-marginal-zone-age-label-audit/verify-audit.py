from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
b = d["primary_b_cell"]
rows = b["table_partitions"]
n = sum(r["n"] for r in rows)
assert n == b["n"]
weighted = sum(Decimal(r["mean_years_printed"]) * r["n"] for r in rows) / n
assert weighted == Decimal(b["same_age_years"])
total = d["full_cutaneous_all_involvement_total"]
primary = d["primary_all_histologies_n"]
assert primary + d["secondary_all_histologies_n"] == total
m = next(r for r in rows if r["label"] == "PCMZL")
pct = lambda de: str((Decimal(100) * m["n"] / de).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))
pct1, pct2 = pct(total), pct(primary)
assert pct1 == d["pcmzl_printed_pct"]["table_1_full_population"]
assert pct2 == d["pcmzl_printed_pct"]["table_2_current_primary_population"]
result = {
    "b_cell_cohort_n": n,
    "b_cell_reported_age_range_years": b["age_range_years"],
    "b_cell_same_printed_age_years": b["same_age_years"],
    "text_age_label": b["text_age_label"],
    "table_age_label": b["table_age_label"],
    "weighted_arithmetic_of_published_subgroup_mean_centers_years": str(weighted),
    "pcmzl_subgroup_n": m["n"], "pcmzl_age_range_years": m["age_range_years"],
    "pcmzl_table_denominators": {"table_1_all": total, "table_2_primary": primary},
    "pcmzl_reproduced_percentages": {"table_1_all": pct1, "table_2_primary": pct2},
}
print(json.dumps(result, ensure_ascii=False, indent=2))
