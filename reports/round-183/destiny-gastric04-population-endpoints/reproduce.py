#!/usr/bin/env python3
"""Offline reconstruction of public aggregate role assignments in DESTINY-Gastric04."""
from decimal import Decimal, ROUND_HALF_UP
from json import loads
from pathlib import Path

e = loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
f = e["first_cut"]
s = f["safety"]
o = f["corr"]
d = e["printed_downstream"]
all_n = f["n_randomized"]
elig = o["eligible_n"]
counts = o["responders"]
def D(x):
    return Decimal(str(x))
def pct(x,n):
    return D(100)*x/n
def display(x,n):
    return pct(x,n).quantize(Decimal(".1"), rounding=ROUND_HALF_UP)
def counts_matching(p,n):
    return [k for k in range(n+1) if display(k,n) == D(p)]
def pair_display(xs,ns):
    return [display(x,n) for x,n in zip(xs,ns)]
def widths(pair):
    return D(pair[0]) - D(pair[1])

assert sum(all_n)==494 and sum(s["population"])==477
assert sum(f["os"]["events"])==266 and f["os"]["p_asco_ema"] < f["os"]["boundary"]
assert [a-b for a,b in zip(all_n,elig)]==[11,11]
assert f["corr"]["randomized_at_least_days_before_cut"]==77
assert [c+p for c,p in zip(o["complete"],o["partial"])]==counts
assert pair_display(counts,elig)==[D(x) for x in o["pct"]]
assert [counts_matching(k,n) for k,n in zip(o["pct"],all_n)]==[[109],[]]
assert pair_display(counts,all_n)==[Decimal("42.3"),Decimal("27.8")]
assert d["pumch_os_medians"]==f["os"]["med_month"] and d["pumch_km24_percent"]==f["os"]["km24_percent"]
assert set(d["pumch_credited_scope"]) & set(d["original_scope"])=={"gastroesophageal junction adenocarcinoma"}
assert d["interview_reported_enrollment"]-sum(all_n)==247
assert d["interview_grade3plus_teae_pct"]==s["grade3plus_drug_related_pct"]
assert d["interview_grade3plus_teae_pct"]!=s["grade3plus_teae_pct"]
assert pair_display(s["adjudicated_drug_related_ild_people"],s["population"])==[D(x) for x in s["adjudicated_drug_related_ild_pct"]]
assert [counts_matching(k,n) for k,n in zip(s["grade3plus_drug_related_pct"],s["population"])]==[[122],[126]]
assert [counts_matching(k,n) for k,n in zip(s["grade3plus_teae_pct"],s["population"])]==[[166],[172]]

print("Trial populations: randomized", all_n, "early response eligible", elig, "safety", s["population"])
print("ORR using eligible groups: %.6f / %.6f%%" % (pct(counts[0],elig[0]), pct(counts[1],elig[1])))
print("Printed 29.1% from 248:", counts_matching(29.1,248))
print("OS events %d; median gap %.1f months; KM 24 month gap %.1f pp" %
      (sum(f["os"]["events"]), widths(f["os"]["med_month"]), widths(f["os"]["km24_percent"])))
print("Grade >=3 TEAE vs treatment-related gap magnitudes, per arm:", [abs(D(a)-D(b)) for a,b in zip(s["grade3plus_teae_pct"],s["grade3plus_drug_related_pct"])])
print("Document-specific enrollment difference:",d["interview_reported_enrollment"]-sum(all_n))
