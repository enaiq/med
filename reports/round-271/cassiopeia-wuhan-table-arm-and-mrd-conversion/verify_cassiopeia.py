from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

trial = evidence["trial"]
a, b = trial["first"], trial["second"]
table = evidence["cn_table"]
cv = b["conversion"]

assert sum(a["n"]) == a["total"] == 1085
assert sum(b["n"]) == sum(b["by_first_arms"]) == b["total"] == 886
assert all(x <= y for x, y in zip(b["by_first_arms"], a["n"]))
assert table["arms"] == a["arms"] and table["arms"] != b["arms"]
assert table["body_correct_arm_labels"] == b["arms"]
assert table["n"] == b["n"] and table["n"] != a["n"]
assert table["followup_months"] == b["followup_from_second_randomization_months"]["median"]
assert table["pfs_median_months"] == b["pfs_median_months"]

def shown(k, n, precision):
    return (Decimal(100) * k / n).quantize(Decimal(precision), rounding=ROUND_HALF_UP)

pairs = list(zip(cv["counts"], cv["n"], b["n"]))
assert all(k <= n < full for k, n, full in pairs)
assert [shown(k, n, "0.1") for k, n, _ in pairs] == [
    Decimal(str(x)) for x in cv["as_printed_pct"]
]
assert [int(shown(k, n, "1")) for k, n, _ in pairs] == table["mrd_percent"]
for k, n, _ in pairs:
    print(f"MRD conversion: {k}/{n} = {shown(k, n, '0.1')}% -> {shown(k, n, '1')}%")
print(f"First randomisation {a['n']}; second randomisation {b['n']}; endpoint/arm labels separated.")
