"""Reconcile the BELOB aggregate counts using the standard library."""
import json
from pathlib import Path

e = INPUT if "INPUT" in globals() else json.loads(
    Path(__file__).with_name("evidence.json").read_text(encoding="utf-8")
)
d = e["aggregate"]
rows = d["reported_arms"]
randomized = sum(g["randomized"] for g in rows)
eligible = sum(g["eligible"] for g in rows)
selected = sum(g["eligible"] for g in rows[:3])
assert randomized == d["n_enrolled"] == 153
assert eligible == d["n_eligible_conference"] == 148
assert selected == e["sources"]["cn2016"]["printed_n"] == 140
assert randomized - eligible == 5
assert eligible - selected == rows[3]["eligible"] == 8
assert randomized - selected == 13
assert sum(g["eligible"] for g in rows[2:]) == d["combined"]["eligible"] == 52
assert sum(g["randomized"] for g in rows[2:]) == d["combined"]["randomized"] == 55
assert [g["os9"] for g in rows[:3]] == e["sources"]["cn2016"]["printed_os9"]
print(f"Randomized {randomized}; eligible {eligible}; three reported eligible strata {selected}.")
print(f"Difference: {randomized-eligible} across eligibility, {eligible-selected} in the fourth eligible stratum.")
