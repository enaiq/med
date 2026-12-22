"""Verify printed threshold roles and public aggregate arithmetic only."""
import json
from decimal import Decimal
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

trial = evidence["trial"]
printed = evidence["check"]["within_publication"]
meeting = evidence["check"]["author_meeting_abstract"]
boundary = printed["threshold"]
relations = {">": lambda x, cutoff: x > cutoff, ">=": lambda x, cutoff: x >= cutoff}
assert boundary == meeting["threshold"] == 20
assert printed["table_symbol"] == meeting["exploratory_symbol"] == ">="
assert printed["narrative_symbol"] == ">"
assert not relations[printed["narrative_symbol"]](boundary, boundary)
assert relations[printed["table_symbol"]](boundary, boundary)
total = sum(trial["n_randomized_by_arm"])
subset = sum(printed["n_table_by_arm"])
assert (total, subset) == (trial["n_randomized"], 109) == (622, 109)
assert round(Decimal(100) * subset / total, 1) == Decimal("17.5")
assert printed["median_os_table_months"] == meeting["median_os_months"]
assert printed["median_pfs_table_months"] != meeting["median_os_months"]
print(f"cutoff boundary={boundary}: prose > vs table >=; table population {subset}/{total}=17.5%")
print("CPS >=20 author meeting OS matches the domestic OS cells; PFS cells are separate.")
