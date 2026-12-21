"""Check printed AZA-AML-001 fields, without recomputing survival fits."""
from decimal import Decimal as D
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

t, r = evidence["trial"], evidence["published"]
assert sum(t["arm_sizes"]) == t["randomized_n"] == 488
pm, pd, se = (r[k] for k in ("abstract_primary", "discussion_primary", "abstract_prespecified_sensitivity"))
assert pm["median"] == pd["median"] == r["domestic_index"]["median"] == ["10.4", "6.5"]
assert pm["hr"] == pd["hr"] == "0.85" and pm["p"] == pd["p"] == "0.1009"
lo_gap = D(pm["ci"][0]) - D(pd["ci"][0])
assert lo_gap == D("0.09") and pm["ci"][1] == pd["ci"][1]
for m in (pm, pd):
    assert D(m["ci"][0]) < D("1") < D(m["ci"][1])
assert se["median"] == ["12.1", "6.9"] and se["hr"] == "0.76" and se["p"] == "0.0190"
assert se["ci"] == ["0.60", "0.96"]
print(f"Primary ITT 241+247=488; both main print intervals include 1; lower-bound gap {lo_gap}.")
print("Primary P=0.1009; prespecified censoring sensitivity P=0.0190.")
