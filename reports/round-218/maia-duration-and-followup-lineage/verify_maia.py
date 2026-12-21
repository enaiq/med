"""Offline cross-check of published MAIA aggregate labels and rounded values."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
s = e["sources"]
cn21, a19 = s["domestic_2021"], s["ash_2019_update"]
cn23, a22 = s["domestic_2023"], s["ash_2022_update"]
l21, final = s["lancet_2021"], s["final_2026"]
assert all(s[key]["arm_n"] == [368, 369] for key in s if "arm_n" in s[key])
assert cn21["median_pfs_months"] == a19["median_pfs_months"]
assert cn21["pfs_at_36mo_pct"] == a19["pfs_at_36mo_pct"]
assert cn21["median_os_months_as_labeled"] == a19["median_dor_months"]
assert a19["dor_population"] == "Responders"
assert l21["median_os_months"] == [None, None]
assert [r["doi"] for r in cn23["actual_references"]] == [a22["doi"], l21["doi"]]
assert cn23["followup_months_displayed"] == a22["median_followup_months"]
assert cn23["median_pfs_months"] == a22["median_pfs_months"]
assert cn23["median_os_months"] == a22["median_os_months"]
assert s["hematosphere_2023_p09"]["median_followup_months"] == a22["median_followup_months"]
assert final["median_os_months"] == s["domestic_2026_control"]["median_os_months"]
assert final["median_followup_months"] == s["domestic_2026_control"]["median_followup_months"]

# Conditional only: a KM median observed on the same time origin does not
# exceed the maximum available observation time. Preserve display rounding.
followup = Decimal(str(cn23["followup_months_displayed"]))
median_os = Decimal(str(a22["median_os_months"][1]))
half_unit = Decimal("0.05")
gap = (median_os - half_unit) - (followup + half_unit)
assert gap == Decimal("0.90")
primary = s["primary_2019"]
for n, d, printed in zip(primary["pfs_events"], primary["arm_n"], primary["pfs_event_pct"]):
    observed = (100 * Decimal(n) / d).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
    assert observed == Decimal(str(printed))
    print(f"Initial PFS event proportion positive control: {n}/{d} = {observed}%")

print("2019 median PFS / 36-month PFS:", a19["median_pfs_months"], a19["pfs_at_36mo_pct"])
print("2021 Chinese OS label vs 2019 ASH DoR label:", cn21["median_os_months_as_labeled"], a19["median_dor_months"])
print("2021 / 2022 / 2026 author-reported OS by distinct version:",
      l21["median_os_months"], a22["median_os_months"], final["median_os_months"])
print(f"64.5 classified as median follow-up in author source; conditional lower separation from 65.5: {gap} month")
print("MAIA aggregate checks passed")
