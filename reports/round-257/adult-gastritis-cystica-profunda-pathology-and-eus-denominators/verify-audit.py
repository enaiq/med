#!/usr/bin/env python3
"""Replay two public aggregate denominator checks using Python stdlib."""
from decimal import Decimal, ROUND_HALF_UP
import json
import math
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def percent(k, n):
    return Decimal(100) * k / n

def display(value, ndigits=1):
    return str(value.quantize(Decimal(1).scaleb(-ndigits), rounding=ROUND_HALF_UP))

li = d["li"]
L = {}
for key in ("neoplastic", "nonneoplastic"):
    a = li[key]
    n = li["n"]
    p = percent(a["printed_n"], n)
    L[key] = {
        "component_sum": sum(a["counts"]),
        "displayed_pct": a["printed_pct"],
        "recomputed_pct": display(p, 8),
        "recomputed_1dp": display(p),
        "matching_numerators_at_n": [k for k in range(n + 1) if display(percent(k, n)) == a["printed_pct"]],
    }
    assert L[key]["component_sum"] == a["printed_n"]
assert sum(a["component_sum"] for a in L.values()) == li["n"]
assert L["neoplastic"]["matching_numerators_at_n"] == [19]
assert L["nonneoplastic"]["matching_numerators_at_n"] == []
L["printed_pct_sum"] = str(sum(Decimal(li[k]["printed_pct"]) for k in ("neoplastic", "nonneoplastic")))
L["nonneoplastic_gap_pp"] = display(Decimal(li["nonneoplastic"]["printed_pct"]) - percent(12, 31), 8)
L["nearby_pct_grid_1dp"] = [display(percent(k, li["n"])) for k in (15, 16)]

j = d["jiang"]
groups = []
for a in j["groups"]:
    assert a["yes"] + a["no"] == a["reported_eus_n"]
    assert a["prose_numerator"] == a["yes"]
    assert a["prose_denominator"] == a["no"]
    total = a["reported_eus_n"]
    p = percent(a["yes"], total)
    e = display(percent(total, j["matched_each"]))
    assert e == a["reported_eus_pct"]
    prose_percent = display(percent(a["prose_numerator"], a["prose_denominator"]))
    assert prose_percent == a["prose_pct"]
    groups.append({
        "role": a["role"],
        "yes_no": [a["yes"], a["no"]],
        "eus_assessed": total,
        "eus_pct_of_matched_1dp": e,
        "printed_prose_pct": prose_percent,
        "yes_of_assessed_pct": display(p, 8),
        "yes_of_assessed_pct_1dp": display(p),
    })
(a, b), (c, e) = [g["yes_no"] for g in groups]
x2 = (a + b + c + e) * (a * e - b * c)**2 / ((a + b) * (c + e) * (a + c) * (b + e))
p_asymptotic = math.erfc(math.sqrt(x2 / 2.0))
assert f"{p_asymptotic:.3f}" == f"{float(j['table_p']):.3f}"
out = {"li": L, "jiang": {"groups": groups, "pearson_uncorrected_df1": round(x2, 12), "pearson_p": round(p_asymptotic, 12), "printed_p": j["table_p"]}}
print(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=2))
