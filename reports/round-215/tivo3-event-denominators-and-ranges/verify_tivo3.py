#!/usr/bin/env python3
"""Verify TIVO-3 published aggregate labels and counts, offline."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

E = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def fmt(x, digits=1):
    return str(Decimal(x).quantize(Decimal(10) ** -digits, rounding=ROUND_HALF_UP))

def percent(a, n):
    return fmt(100 * Decimal(a) / n)

itt = E["trial"]["itt"]
sex = E["sex"]
assert itt == [175, 175]
assert [percent(x, n) for x, n in zip(sex["cn"]["men"], itt)] == ["14.9", "73.1"]
assert [percent(x, n) for x, n in zip(sex["fda_table8"]["men"], itt)] == sex["cn"]["men_print_pct"]
assert [percent(x, n) for x, n in zip(sex["fda_table8"]["women"], itt)] == sex["cn"]["women_print_pct"]
assert [m + w for m, w in zip(sex["cn"]["men"], sex["cn"]["women"])] == [75, 175]
assert [m + w for m, w in zip(sex["fda_table8"]["men"], sex["fda_table8"]["women"])] == itt

p = E["pfs"]
irr = p["fda_table12"]
inv = p["fda_table14_inv_row1"]
assert irr["denom"] == inv["denom"] == itt
assert irr["event"] == [a + b for a, b in zip(irr["progression"], irr["death"])]
assert irr["event"] == p["cn_irr_called_evaluable_n"]
assert inv["event"] == p["cn_inv_called_evaluable_n"]
assert inv["hrCI"] == p["cn_inv_trailing_ci"]
for i, x in enumerate(p["fda_table15_irr_vs_inv"]["tables"]):
    assert sum(map(sum, x)) == itt[i]
    assert sum(x[0]) == inv["event"][i]
    assert x[0][0] + x[1][0] == irr["event"][i]
    assert x[0][1] + x[1][1] == irr["censored"][i]
    assert sum(x[1]) == itt[i] - inv["event"][i]

source = p["lancet_first_abstract"]["CI_months"]
rounded = [[fmt(x) for x in a] for a in source]
for i, printed in enumerate(p["ASCO2020_5062"]["CI_print_order"]):
    assert Decimal(printed[0]) > Decimal(printed[1])
    assert list(reversed(printed)) == rounded[i]
assert list(reversed(p["ASCO2019_541"]["CI_print_order"][1])) == rounded[1]

b = E["bor"]
assert b["fda_table20_n"] == b["domestic_declared_n"] == itt
assert [sum(x) for x in b["counts"]] == [172, 175]
assert [n - sum(x) for n, x in zip(itt, b["counts"])] == [3, 0]
assert [sum(x[:2]) for x in b["counts"]] == b["orr_num"]
assert [percent(a, n) for a, n in zip(b["orr_num"], itt)] == b["domestic_pct"]

print("Published counts reconcile: sex 26/175=14.9%; 126/175=72.0%")
print("PFS event margins: independent 123/175 & 123/175; investigator 124/175 & 129/175")
print("ASCO 5062 95% CI display descending; ascending one-decimal bounds agree with journal")
print("Listed response categories: 172 and 175; ITT ORR: 17.7% and 8.0%")
