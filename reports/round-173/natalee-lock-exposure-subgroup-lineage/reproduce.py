#!/usr/bin/env python3
"""NATALEE concordance checks using only printed aggregates, fully offline."""
from decimal import Decimal as D
from pathlib import Path
import json

e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
d = e["domestic"]
v = e["published_versions"]
a,b,c = (v[k] for k in ("first_efficacy","protocol_final","four_year"))
assert sum(e["trial"]["randomized_arms"]) == e["trial"]["randomized_total"] == 5101
assert [sum(k["idfs_events"]) for k in (a,b,c)] == [426,509,603]
assert [sum(b["idfs_events"])-sum(a["idfs_events"]), sum(c["idfs_events"])-sum(b["idfs_events"])] == [83,94]
assert a["cutoff"] < b["cutoff"] < c["cutoff"]
first = d["annual_china_oncology"]
assert [first["three_year_idfs_percent"],first["hr"],first["ci"],first["median_idfs_followup_months"]] == [
    a["three_year_idfs_percent"],a["hr"],a["ci"],a["median_idfs_followup_months"]]
assert first["p_as_printed"] == b["printed_p"] != a["printed_p"]
ratio = D(str(a["printed_p"]))/D(str(b["printed_p"]))
assert ratio == 5
print("iDFS events by successive lock: 426, 509, 603 (increments 83, 94).")
def gap(xs):
    return D(str(xs[0]))-D(str(xs[1]))
for k in a,b,c:
    print(k["cutoff"], "3-year landmark rates:", k["three_year_idfs_percent"],
          "displayed gap:", gap(k["three_year_idfs_percent"]), "pp.")
print(f"First to final printed P ratio {ratio}; tests and locks separately identified.")
assert gap(c["four_year_idfs_percent"]) == D("4.9")
assert d["annual_jebm"]["four_year_idfs_percent"] == c["four_year_idfs_percent"]
n = e["trial"]["randomized_arms"][0]
completed = c["ribo_3y_complete"]
assert completed == 1601 and n-completed == 948
assert c["ribo_early_stop"] == 923 and c["ribo_early_stop_ae"] == 509
assert n - completed - c["ribo_early_stop"] == 25
assert n - completed >= c["ribo_early_stop"] >= c["ribo_early_stop_ae"]
assert round(100*completed/n,1) == round(100*v["five_year"]["ribo_3y_complete"]/n,1) == 62.8
assert c["ribo_using_at_cutoff"] == 0
print(f"Off-study-drug at cutoff: all {n}; recorded 3-year completions {completed} ({100*completed/n:.3f}%);"
      f" complement {n-completed}, trial-reported early stops {c['ribo_early_stop']}.")
n0 = v["early_n0"]
assert d["caca"]["three_year_idfs_percent"] == n0["three_year_idfs_percent"]
assert sum(n0["n"]) == 613
assert n0["ci"][0] < 1 < n0["ci"][1]
assert v["five_year"]["n0_idfs_ci"][1] < 1
print("N0: 2023 interval", n0["ci"], "; 5-year interval", v["five_year"]["n0_idfs_ci"], ".")
os6=v["six_year"]
assert sum(os6["os_events"]) == 383 and gap(os6["six_year_os_percent"]) == D("2.13")
print("6-year descriptive OS: 383 events, displayed landmark difference 2.13 pp.")
