"""Check the published adult MAPS baseline strata using the standard library."""
import json
from pathlib import Path

data = INPUT if "INPUT" in globals() else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
)
t = data["aggregate_table"]
rows = [t["epithelioid"], t["sarcomatoid_or_mixed"]]
column_totals = [sum(col) for col in zip(*rows)]
row_totals = list(map(sum, rows))
pct = [100 * n / t["total_n"] for n in row_totals]
assert column_totals == t["group_n"] == [223, 225]
assert row_totals == t["printed_totals"] == [361, 87]
assert sum(row_totals) == sum(column_totals) == t["total_n"] == 448
assert list(map(round, pct)) == t["printed_overall_percent"] == [81, 19]
print(f"Arms: {column_totals}; strata: {row_totals}; total: {t['total_n']}.")
print("Strata percentages:", " / ".join(f"{p:.2f}%" for p in pct))
