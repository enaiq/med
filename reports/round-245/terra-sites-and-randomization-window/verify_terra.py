"""Check site labels, public month windows, and aggregate alignment for TERRA."""
import json
from datetime import date
from pathlib import Path

if "INPUT" not in globals():
    INPUT = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
f = INPUT["published_fields"]
h, j = f["hospital"], f["jco"]
assert (h["sites"], j["sites"]) == (30, 30)
assert h["arms"] == j["arms"] == [271, 135]
assert sum(j["arms"]) == h["total"] == j["total"] == 406
field = "continents_or_places"
assert set(h[field]) - set(j[field]) == {"中国台湾地区"}
assert set(j[field]) - set(h[field]) == {"泰国"}
assert all(f[k][field] == j[field] for k in ("chinese_journal_control", "sponsor_control", "iqwig"))
start, end = map(date.fromisoformat, j["dates"])
j_months = [v.isoformat()[:7] for v in (start, end)]
assert j_months == ["2013-10", "2015-06"]
assert h["months"] == ["2013-12", "2015-06"]
assert h["months"][1] == j_months[1]
for k in ("os_medians_months", "os_hr", "os_ci95", "p"):
    assert h[k] == j[k]
assert (h["os_cutoff"], h["dated_reported_os_events"]) == (f["iqwig"]["second_cutoff"]["date"], f["iqwig"]["second_cutoff"]["event_count"])
print("30 sites: hospital-only label 中国台湾地区; JCO-only label 泰国.")
print("406 = 271+135; JCO randomization 2013-10-16 to 2015-06-15, hospital months 2013-12 to 2015-06.")
print("OS point estimate, interval and reported P agree; the 316-event cutoff agrees with the IQWiG source.")
