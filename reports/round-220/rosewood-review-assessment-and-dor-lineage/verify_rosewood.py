"""Offline ROSEWOOD field checks using published aggregates only."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

s = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["sources"]
c = s["china_consensus"]
p = s["primary_jco"]
f = s["fda_label"]
t = s["final_2026"]
assert c["actual_reference_51"] == p["doi"]
assert p["statistical_roles"]["ICR"] == "primary ORR" and p["statistical_roles"]["safety"] == "secondary"
assert t["safety_set_type"] == "treated" and t["randomized_n"] == p["randomized_n"]
assert f["randomized_n"] == p["randomized_n"] == [145, 72]
assert p["orr_icr_rounded_pct"] == f["orr_icr_rounded_pct"]
for n, d, intended in zip(f["orr_icr_count"], f["randomized_n"], f["orr_icr_rounded_pct"]):
    p100 = Decimal(100 * n) / d
    assert p100.quantize(Decimal("1"), rounding=ROUND_HALF_UP) == intended
    print(f"ORR: {n}/{d} = {p100:.6f}% -> {intended}%")

assert f["dor_18mo_pct"] == [69, 42]
assert f["dor_18mo_pct"][0] == s["domestic_industry_text"]["zo_dor_phrase_pct"]
assert f["estimator"] == "Kaplan–Meier" and "among responders" in f["estimand"]
assert p["median_study_followup_months"] == 20.2 and f["median_dor_followup_months"] == 19
print(f"18-month DoR for responders: {f['dor_18mo_pct']}% ({f['estimator']}); "
      f"same printed ZO number as the randomized-set ORR but a separate field")

d = t["median_dor"]
assert d["point_units"] == "months" and d["ci_suffix_as_printed"] == "%"
slots = 0
for role in ("ICR", "INV"):
    v = d[role]
    for m, lo, hi, rate in zip(v["median"], v["lower"], v["upper"], v["rate_at_36_months_pct"]):
        assert lo <= m <= hi
        slots += 1
        print(f"{role}: median {m} months; printed CI {lo}–{hi}{d['ci_suffix_as_printed']}; 36-month rate {rate}%")
assert slots == 4
assert t["orr_icr_pct"] != t["orr_investigator_pct"]
print("ROSEWOOD aggregate checks passed")
