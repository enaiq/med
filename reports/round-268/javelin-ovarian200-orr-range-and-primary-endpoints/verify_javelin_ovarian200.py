import json
from decimal import Decimal
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

g = e["domestic_guideline"]
t = g["same_publication_table"]
lo, hi = map(Decimal, g["range_orr_percent"])
mono = Decimal(t["orr_percent"][t["arm_order"].index("阿维鲁单抗")])
assert g["range_reference_inclusive"][0] <= t["citation_number"] <= g["range_reference_inclusive"][1]
assert mono < lo < hi and lo - mono == Decimal("2.2")
print("ORR cited lower bound / Table 6 monotherapy / percentage-point gap:", lo, mono, lo - mono)
trial = e["trial"]
assert sum(trial["randomized"]) == t["n"] == 566
assert [r["name"] for r in trial["co_primary"]] == ["PFS", "OS"]
for row in trial["co_primary"]:
    endpoint = row["name"]
    assert e["domestic_media"]["printed_medians"][endpoint.lower()] == row["medians_months"]
    combined, control, single = map(lambda x: Decimal(str(x)), row["medians_months"])
    assert single < control < combined
    assert row["hr_vs_pld"][0] < 1 < row["hr_vs_pld"][1]
    print(endpoint, "combination/PLD/monotherapy:", combined, control, single, "reported one-sided p:", row["p_one_sided"])
assert Decimal(str(trial["co_primary"][0]["medians_months"][0])) == mono
