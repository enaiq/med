#!/usr/bin/env python3
"""Reproduce public METEOR aggregate checks. Standard library; offline."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
D = Decimal
q = e["line_and_subgroup"]
c = e["counts"]
v = e["versions"]

def pct(n, d):
    return 100 * D(n) / D(d)

def shown(n, d):
    return int(pct(n, d).quantize(D("1"), rounding=ROUND_HALF_UP))

def cells(rows):
    return [sum(row) for row in rows], [sum(col) for col in zip(*rows)]

actual = c["mother_itt_arms"]
printed = c["fda_print11_itt_arms"]
assert sum(printed) == 568 and c["fda_print11_itt_total"] - sum(printed) == 90
assert actual == c["fda_tables4_5_itt_arms"] and sum(actual) == 658
assert sum(c["first375_arms"]) == 375
assert all(a <= b for a, b in zip(c["first375_arms"], actual))
print(f"FDA print11: {printed} -> {sum(printed)}; stated {sum(actual)}; difference {sum(actual)-sum(printed)}")
print(f"ITT / PITT: {actual} / {c['first375_arms']}")

for label in ("first", "second"):
    osr = c[f"fda_table17_{label}_interim"]
    rebuilt = [sum(pair) for pair in zip(osr["censored"], osr["deaths"])]
    assert rebuilt == actual
    assert sum(osr["deaths"]) == (202 if label == "first" else 320)
    print(f"FDA table17 {label}: censored+event -> {rebuilt}; cumulative events {sum(osr['deaths'])}")

rows = q["fda_table5_itt_rows_ecrf_columns_ivrs"]
margins = [cells(rows[arm]) for arm in ("cabozantinib","everolimus")]
assert [sum(r) for r, _ in margins] == actual
ecrf = [r for r, _ in margins]
ivrs = [r for _, r in margins]
assert ecrf == [[235,95],[229,99]]
assert ivrs == [[233,97],[231,97]]
assert [sum(t) for t in zip(*ecrf)] == [sum(t) for t in zip(*ivrs)] == [464,194]
print(f"Prior VEGFR inhibitor counts [one, >=2]: eCRF {ecrf}, IVRS {ivrs}; total >=2 {pct(194,658):.8f}%")

assert q["required_prior_agents_at_least"] == 1 and q["consensus_label"] == "一线"
assert list(map(D, q["pfs_month_display"])) == [D(str(x)) for x in q["bone_pfs_months"]]
assert D(str(q["bone_os_months"][0])).quantize(D("1"), rounding=ROUND_HALF_UP) == D(q["os_month_display"][0])
assert D(str(q["bone_os_months"][1])) == D(q["os_month_display"][1])
n_bone = sum(q["bone_n"])
assert n_bone == 142
print(f"Bone subgroup [{q['bone_n'][0]},{q['bone_n'][1]}]: {pct(n_bone,sum(actual)):.8f}% of total; integer OS 20 matches 20.1")

for key in ("nejm_first375_orr_irc","fda_itt_orr_irc","fda_itt_orr_investigator"):
    row = v[key]
    calculated = [shown(r,n) for r,n in zip(row["responders"],row["denoms"])]
    assert calculated == row["pct"]
    print(f"{key}: {calculated}%")

a,b = v["nejm_first_os"],v["fda_second_os"]
assert a["p"] > a["threshold"] and b["p_rounded_ivr"] < b["threshold"]
assert a["deaths"] < b["deaths"] < a["planned_final_deaths"] == b["planned_final_deaths"]
print(f"OS interim information fractions: {pct(a['deaths'],a['planned_final_deaths']):.8f}%, {pct(b['deaths'],b['planned_final_deaths']):.8f}%")
print("PASS")
