#!/usr/bin/env python3
"""Check published adult aggregate percentages. Python standard library only."""
import json
from fractions import Fraction
from pathlib import Path

d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
ec = d["ec1"]
a = d["aethera"]

def percent(x, n):
    return Fraction(100*x, n)

def whole(x):
    r = x + Fraction(1, 2)
    return r.numerator // r.denominator

def rates(row):
    return list(map(percent, row["num"], row["den"]))

def calc(row):
    return [whole(x) for x in rates(row)]

def display(label, row):
    print(label + ": " + " / ".join(f"{x}/{n} = {float(p):.4f}%"
          for x, n, p in zip(row["num"], row["den"], rates(row))))

sets = ec["sets"]
assert sum(ec["randomized"]) == 1334 and sum(a["randomized"]) == 329
assert sets["ever_pn"]["num"] == sets["improved_or_resolved"]["den"]
assert sets["ever_pn"]["den"] == sets["ongoing"]["den"]
assert calc(sets["ever_pn"]) == ec["initial_occurrence_display"]
assert calc(sets["improved_or_resolved"]) == ec["chinese_incidence_display"]
assert calc(sets["ongoing"]) == ec["chinese_ongoing_display"]
for name, row in sets.items():
    display("ECHELON-1 " + name, row)
p, q = rates(sets["ever_pn"])
print(f"ECHELON-1 incidence risk difference: {float(p-q):.4f} pp")

initial = a["initial_irf_pfs"]
later = a["five_year_second_subsequent_or_death"]
assert calc(initial) == initial["published_percent"] == later["published_percent"]
display("AETHERA initial IRF-PFS events", initial)
def compatible_integer_counts(n, displayed):
    return [k for k in range(n+1) if whole(percent(k, n)) == displayed]
candidates = [compatible_integer_counts(n, shown)
              for n, shown in zip(initial["den"], later["published_percent"])]
assert candidates == [[59, 60], [75, 76]]
print(f"AETHERA conditional arithmetic only, displayed 36%/46%: {candidates}")
print("AETHERA endpoint HRs, separately published (no count-based HR estimation):")
for key in ("initial_irf_pfs", "ema2016_first_subsequent_ttnt",
            "five_year_second_subsequent_or_death", "five_year_pfs"):
    r = a[key]
    assert 0 < r["ci"][0] <= r["hr"] <= r["ci"][1]
    print(f"  {key}: {r['hr']:g} {r['ci']}")
assert calc(a["broad_pn_safety"]) == a["broad_pn_safety"]["display"]
assert calc(a["sensory_pn_initial"]) == a["sensory_pn_initial"]["display"]
display("AETHERA broad PN, EMA", a["broad_pn_safety"])
display("AETHERA initial sensory PN", a["sensory_pn_initial"])
pn = a["five_year_pn_followup"]
assert 0 <= pn["affected_completely_resolved_percent"] <= pn["affected_improved_or_resolved_percent"] <= 100
print("AETHERA five-year conditional (ever-PN) improvement/resolution and complete resolution:",
      pn["affected_improved_or_resolved_percent"], pn["affected_completely_resolved_percent"])
print("PASS")
