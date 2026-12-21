"""Offline checks of published ORIENT-11 aggregate reporting only."""
import json
from pathlib import Path
try:
    d = INPUT
except NameError:
    d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

f = d["findings"]
cn, first, final = f["CN"], f["first"], f["final"]
true_n = sum(first["randomized"])
assert true_n == f["domestic_control"]["n"] == 397
assert true_n - cn["printed_enrolled"] == 40
assert first["randomized"] == final["randomized"]
assert cn["numbers"] == first["numbers"]
assert f["domestic_control"]["pfs_hr"] == first["numbers"]["hr"]
assert len({first["numbers"]["hr"], f["domestic_control"]["os_hr"], final["hr"]}) == 3
assert sum(final["events"]) == 243

def numerator_window(n, pct_tenths):
    return [k for k in range(n + 1)
            if (2*pct_tenths-1)*n <= 2000*k < (2*pct_tenths+1)*n]

expected = {"male": [303], "stage_iv": [361]}
for label, printed in cn["baseline_percent_tenths"].items():
    window = numerator_window(true_n, printed)
    alternate = numerator_window(cn["printed_enrolled"], printed)
    assert window == expected[label] and alternate == []
    print(f"{label}: n={true_n} {window}; n={cn['printed_enrolled']} {alternate}")
print(f"{true_n} randomized versus {cn['printed_enrolled']} printed, difference {true_n-cn['printed_enrolled']}")
print(f"PFS HR {first['numbers']['hr']}; final OS HR {final['hr']}; final events {sum(final['events'])}")
