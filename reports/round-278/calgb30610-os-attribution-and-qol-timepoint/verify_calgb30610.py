"""Reproduce version-matched published group calculations without network."""
import json
from decimal import Decimal
from pathlib import Path

try:
    ev = INPUT
except NameError:
    ev = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s = ev["sources"]
i, l, q = (s[key] for key in ("ion", "ilcn", "qol"))
assert i["identifies_2021_asco_abstract"] == l["identifies_2021_asco_abstract"] == 8505
assert i["years"] == l["years"] == [2, 5]
assert i["percent"]["A"] == l["percent"]["B"]
assert i["percent"]["B"] == l["percent"]["A"]
assert i["percent"]["A"] != l["percent"]["A"]
assert q["measure"] == "FACT-L TOI" and q["primary_time_weeks"] == 12
d = {week: Decimal(str(a)) - Decimal(str(b)) for week, (a, b) in q["mean_baseline_change_AB_by_week"].items()}
assert d == {k: Decimal(str(v)) for k, v in ev["calculated"]["qol_A_minus_B"].items()}
assert d["3"] > 0 > d["12"]
assert s["medlive"]["os_median_months_AB"] == l["os_median_months_AB"]
assert s["medlive"]["os_hr_95ci"] == l["os_hr_95ci"] and s["medlive"]["os_p"] == l["os_p"]
jco, cn = s["jco"], s["med2023"]
assert all(jco[k] == cn[k] for k in ("os_median_months_AB", "analysis_n_AB", "os_at_5_years_AB", "os_p"))
assert sum(jco["analysis_n_AB"]) == ev["calculated"]["analyzed_total"] == 638
delta = Decimal(str(l["os_median_months_AB"][0])) - Decimal(str(jco["os_median_months_AB"][0]))
assert delta == Decimal(str(ev["calculated"]["A_median_conference_minus_full_months"]))
print("ASCO 8505 coverage: 2-year and 5-year pairs swapped between reports")
print("FACT-L TOI A-B: week 3 +4.7, week 12 -4.8")
print("JCO analyzed N: 638; A median OS differed by 0.4 months across versions")
