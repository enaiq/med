#!/usr/bin/env python3
"""Recompute only publicly tabulated HER2CLIMB aggregate numbers. Offline."""
from datetime import date
from decimal import Decimal as D
import json
from pathlib import Path

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
a, b = data["trials"]["her2climb"], data["trials"]["her2climb02"]
f = data["domestic"]["fudan"]
s = a["enrollment_analyzed"]
assert sum(a["randomized_arms"]) == a["randomized_n"] == 612
assert sum(a["brain_arms"]) == a["brain_n"] == 291
assert a["first_primary_pfs_n"] == 480
assert (a["phase_current"], b["phase_current"]) == ("PHASE2", "PHASE3")
assert a["nct"] != b["nct"]
assert data["trials"]["moulder"]["number_treated"] < a["brain_n"]
print(f"Randomized {a['randomized_n']}; initial primary PFS {a['first_primary_pfs_n']};"
      f" baseline brain metastases {a['brain_n']} ({100*a['brain_n']/a['randomized_n']:.3f}%).")
print(f"Registry phases: {a['nct']} {a['phase_current']}; {b['nct']} {b['phase_current']}.")
first = s["initial_brain_291"]
for r in data["domestic"]["csco"]:
    assert r["label"] == "phase III"
    assert r["claim_ref"] != r["lin_ref"]
    assert (r["brain_n"], r["cns_pfs_mo"], r["os_mo"]) == (
        a["brain_n"], first["cns_pfs_med_mo"], first["os_med_mo"]
    )
    print(f"CSCO {r['display_edition']}: quoted group and four medians match Lin;"
          f" claim link [{r['claim_ref']}], Lin bibliography [{r['lin_ref']}].")

overall = s["all_612_os"]
brain = s["updated_brain_291"]
assert [f["claimed_median_os_months"], f["p"]] == [overall["median_mo"], overall["p"]]
assert f["claimed_median_os_months"] != brain["os_med_mo"]
diff = lambda ms: D(str(ms[0])) - D(str(ms[1]))
assert diff(overall["median_mo"]) == D("5.5")
assert diff(brain["os_med_mo"]) == D("9.1")
days = (date.fromisoformat(brain["online_date"])-date.fromisoformat(f["online_first"])).days
assert days == 8
print(f"OS displayed median differences: all randomized {diff(overall['median_mo'])} months;"
      f" 291 with brain metastases {diff(brain['os_med_mo'])} months;"
      f" subgroup update went online {days} days after Fudan online first.")

u = a["updated_brain_confirmed_response"]
percent = [round(100*k/n, 1) for k,n in zip(u["responders"],u["denominators"])]
assert sum(u["denominators"]) == 75 and percent == u["printed_percent"]
assert data["domestic"]["fudan"]["second_progression_labeled_pfs_months"] == \
       a["selected_after_first_progression"]["median_mo"]
assert data["domestic"]["csco02"]["estimate"]["medians_mo"] == b["brain_median_pfs_mo"]
assert data["domestic"]["csco02"]["estimate"]["hr"] == b["brain_hr"]
print(f"Confirmed intracranial response {u['responders'][0]}/{u['denominators'][0]}"
      f" vs {u['responders'][1]}/{u['denominators'][1]} = {percent[0]:.1f}% vs {percent[1]:.1f}%;"
      " distinct from the 291 or 612 populations.")
print("Second-progression result: 30 selected participants, 15.9 vs 9.7 months;"
      " original randomization to second progression or death.")
