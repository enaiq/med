"""Verify published ASPIRE denominators and rounding, offline."""
import json
from pathlib import Path
from decimal import Decimal as D

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def hits(n, printed):
    t = int(D(printed) * 10)
    return [k for k in range(n + 1) if (2000 * k + n) // (2 * n) == t]

v = e["values"]
renal, whole = v["renal_table"], v["randomized"]
shapes = [hits(n, pct) for n, pct in zip(renal["n"], renal["orr_percent"])]
assert shapes == [[], []]
shapes = [hits(n, pct) for n, pct in zip(whole["n"], renal["orr_percent"])]
assert shapes == [[345], [264]] == [[n] for n in whole["orr_events"]]
assert sum(whole["n"]) == v["chinese_news"]["named_treated_total"] == 792
assert sum(v["actual_treated"]["n"]) == 781
assert [a - b for a, b in zip(whole["n"], v["actual_treated"]["n"])] == [4, 7]
assert v["chinese_news"]["os_months"] == v["author_final_OS"]["months"]
print("Renal row ORR integer candidates (79/82): [], []; full cohort: 345/396, 264/396.")
print("Randomized 792 (396/396); actual treated 781 (392/389).")
print("48.3/40.4 months are the final median OS.")
