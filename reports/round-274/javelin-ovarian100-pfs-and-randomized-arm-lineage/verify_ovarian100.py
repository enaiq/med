import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

c, trial = e["chinese"], e["trial"]
row, arms = c["row"], {item["group"]: item for item in trial["arms"]}
assert c["cited_reference"]["doi"] == trial["doi"]
assert len(arms) == 3 and sum(item["n"] for item in arms.values()) == row["n"] == 998
assert "复发" in c["table_title"] and row["population"].startswith("初治")
assert row["pfs_as_printed_months"]["maintenance"] != arms["maintenance"]["median_pfs_months"]
assert row["pfs_as_printed_months"]["control"] is not None and arms["control"]["median_pfs_months"] is None
for group, arm in arms.items():
    est = arm["median_pfs_months"]
    print(f"{group}: randomized n={arm['n']}; source median PFS={est if est is not None else 'NE'}")
print(f"Chinese table PFS entries: {row['pfs_as_printed_months']}")
