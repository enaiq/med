#!/usr/bin/env python3
"""Recalculate public aggregate comparisons only; Python standard library."""
import json
import sys
from pathlib import Path
from fractions import Fraction

source = sys.stdin if "--stdin" in sys.argv else Path(__file__).with_name("evidence.json").open(encoding="utf-8")
with source:
    v = json.load(source)
trial = v["interlace"]
first = trial["meeting_2023"]
last = trial["lancet_2024"]
pub = v["publications"]

def ratio_percent(k, n):
    return Fraction(k * 100, n)

def row(label, ns, ds):
    a, b = [ratio_percent(n, d) for n, d in zip(ns, ds)]
    print(f"{label}: {float(a):.6f}% vs {float(b):.6f}%; difference {float(a - b):+.6f} pp")
    return a - b

def rounding_tenths_of_pct(k, n):
    x = Fraction(1000*k, n) + Fraction(1, 2)
    return x.numerator // x.denominator

both = trial["n"]
assert sum(both) == 500
assert [x+y for x,y in zip(last["imrt_on_trial"],last["crt3d_on_trial"])] == last["ebrt_on_trial"]
row("IMRT / on-trial EBRT", last["imrt_on_trial"], last["ebrt_on_trial"])
a = row("local or pelvic relapse / ITT", last["local_or_pelvic_relapse"], both)
b = row("distant-only relapse / ITT", last["distant_only_relapse"], both)
assert (a,b) == (Fraction(2), Fraction(-26,5))
for field in ("concurrent_ge4","concurrent_full_five","adverse_events_leading_to_discontinuation","definitive_ebrt_on_or_off"):
    row(field, last[field], both)
assert ratio_percent(169-197,250) == Fraction(-56,5)
assert ratio_percent(68-33,250) == Fraction(14)

m = pub["china_media_2024"]
for i, label in enumerate(("pfs","os")):
    place = ("first","second")[i]
    assert m[place+"_pct"][::-1] == first[label+"_5y"]
    assert m[place+"_p"] == first[label+"_p"]
    assert (pub["china_review_interlace_2026"][label+"_5y"],pub["china_review_interlace_2026"][label+"_p"]) == (last[label+"_5y"],last[label+"_p"])
    print(f"2024 media {place} rate/P fingerprint -> 2023 meeting {label.upper()}; 2026 review agrees with Lancet")
assert last["first_relapses"] + last["deaths_without_prior_relapse"] == last["pfs_events"]
assert sum(last["os_deaths_by_arm"]) == last["os_deaths"]
print(f"OS observed / original planned count: {last['os_deaths']}/{last['planned_os_events']} = {float(ratio_percent(last['os_deaths'],last['planned_os_events'])):.3f}%")

e = pub["eortc_55994"]
assert sum(e["n"]) == 626
assert e["secondary_pfs5y"][1] - e["secondary_pfs5y"][0] == 9
print(f"EORTC absolute PFS rate difference = +9 pp for CCRT; ASCO reported HR {e['pfs_hr_ccrt_vs_surgery']} {e['pfs_95ci']}, P={e['pfs_p']}")
c = pub["compassion18"]
k, n = c["china_2026_cr"]
target = round(10*c["china_2026_rate"])
compatible = [d for d in range(k,n+1) if rounding_tenths_of_pct(k,d) == target]
assert compatible == [33]
assert rounding_tenths_of_pct(k,n) == 824
assert rounding_tenths_of_pct(*c["china_2026_trae_ge3"]) == round(10*c["china_2026_trae_percent"])
print(f"COMPASSION-18: {k}/{n} = {float(ratio_percent(k,n)):.6f}%; fixed-numerator arithmetic candidates for 84.8% through n={n}: {compatible}; the safety rate matches its own fraction")
print("Aggregate checks passed.")
