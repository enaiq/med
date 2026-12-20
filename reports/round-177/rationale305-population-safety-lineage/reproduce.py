#!/usr/bin/env python3
"""Offline checks for the published RATIONALE-305 aggregate fields."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

D = Decimal
source = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def pct(n, d):
    return D(n) * 100 / D(d)

def printed(x, places=1):
    return x.quantize(D(1).scaleb(-places), rounding=ROUND_HALF_UP)

def candidates(public_pct, denominator):
    target = D(public_pct)
    return [i for i in range(denominator + 1) if printed(pct(i, denominator)) == target]

def percentages(ns, ds):
    return [printed(pct(n, d)) for n, d in zip(ns, ds)]

def exact_fmt(xs):
    return " / ".join(str(x) for x in xs)

def assert_press(row, ds):
    assert percentages(row["n"], ds) == list(map(D, row["original_pct"]))

versions = source["versions"]
ia, fa = versions["interim"], versions["final"]
for version in (ia, fa):
    assert sum(version["n"]) == version["n_total"]
    assert D(version["one_sided_p"]) < D(version["superiority_boundary"])
    assert printed(D(version["one_sided_p"]), 3) == D(version["pubmed_display_p"])
assert versions["interim_itt"]["met_boundary"] is False
assert (fa["n_total"] - ia["n_total"], ia["event_n"], fa["event_n"]) == (451, 291, 776)
print("Randomised interim TAP >=5 / final ITT:", ia["n_total"], "/", fa["n_total"])
print("Interim TAP and final ITT one-sided p / boundary:",
      ia["one_sided_p"], ia["superiority_boundary"], fa["one_sided_p"], fa["superiority_boundary"])

locations = source["interim_primary_locations"]
for row in locations:
    assert_press(row, ia["n"])
assert [sum(z) for z in zip(*(row["n"] for row in locations))] == ia["n"]
assert locations[0]["domestic_media_pct"][1] == locations[1]["original_pct"][0]
assert sum(D(row["domestic_media_pct"][1]) for row in locations) == D("39.9")
print("Placebo stomach/GEJ source, media total:",
      exact_fmt([row["original_pct"][1] for row in locations]), "; 39.9")

bor = source["interim_best_overall_response"]
for row in bor:
    assert_press(row, ia["n"])
assert [sum(z) for z in zip(*(row["n"] for row in bor))] == ia["n"]
responders = [a+b for a,b in zip(bor[0]["n"],bor[1]["n"])]
assert percentages(responders, ia["n"]) == list(map(D, ia["orr_pct"]))
print("CR+PR in full interim analysis arms:", responders,
      exact_fmt(percentages(responders, ia["n"])))
print("CR/PR among intervention responders:",
      exact_fmt([printed(pct(row["n"][0], responders[0]), 2) for row in bor[:2]]))

safety = source["interim_safety"]
ds = safety["denominators"]
rows = {row["label"]: row for row in safety["rows"]}
for row in rows.values():
    assert_press(row, ds)
for rel, all_cause in [
    ("any-grade treatment-related TEAE", "any TEAE"),
    ("treatment-related grade >=3 TEAE", "all-cause grade >=3 TEAE"),
    ("treatment-related serious TEAE", "all-cause serious TEAE"),
    ("treatment-related TEAE leading to death", "all-cause TEAE leading to death"),
]:
    assert all(x <= y for x, y in zip(rows[rel]["n"], rows[all_cause]["n"]))
grade_total = rows["all-cause grade >=3 TEAE"]["n"]
grade_tr = rows["treatment-related grade >=3 TEAE"]["n"]
claimed = safety["media_print_grade_3_following_which_pct"]
assert claimed == rows["any-grade treatment-related TEAE"]["original_pct"]
grade_candidates = [candidates(p,n) for p,n in zip(claimed,grade_total)]
assert grade_candidates == [[], []]
print("Grade >=3 attributed, percent of all treated:", exact_fmt(percentages(grade_tr, ds)))
print("Grade >=3 attributed, percent of all grade >=3:",
      exact_fmt([printed(pct(n,d),2) for n,d in zip(grade_tr,grade_total)]))
print("Integer candidates for media conditional percentages:", grade_candidates)
fatal = rows["treatment-related TEAE leading to death"]
assert fatal["original_pct"][1] == "0.7"
fatal_media_placebo = safety["media_print_treatment_related_fatal_pct"][1]
fatal_all_dt = rows["all-cause TEAE leading to death"]["n"][1]
assert candidates(fatal_media_placebo, ds[1]) == candidates(fatal_media_placebo, fatal_all_dt) == []
print("Placebo treatment-related fatal, count/risk and 0.2% candidate sets:",
      fatal["n"][1], "/", ds[1], fatal["original_pct"][1],
      [candidates(fatal_media_placebo, d) for d in (ds[1], fatal_all_dt)])

odac = source["odac"]
speaker, sponsor = odac["fda_p3_p4"], odac["sponsor_t9"]
assert speaker["os_months"] == sponsor["os_months"] == ia["os_months"]
assert speaker["os_hr_ci95"] == sponsor["os_hr_ci95"] == [ia["os_hr"]] + ia["os_hr_ci95"]
assert sponsor["high"] == ia["n_total"]
assert speaker["itt_total"] == sponsor["itt_total"] == fa["n_total"]
assert speaker["low"] == sponsor["low"]
assert speaker["high"] - sponsor["high"] == 30
parts = [m["high"] + m["low"] for m in (speaker, sponsor)]
assert parts == [1027, 997]
print("ODAC subgroup closure, FDA presentation vs sponsor briefing:", parts)
print("TAP >=5 share at common ITT denominator, FDA vs original aggregate:",
      exact_fmt([printed(pct(m["high"],m["itt_total"]),4) for m in (speaker,sponsor)]))
print("All offline assertions passed.")
