#!/usr/bin/env python3
"""Reproduce E1505 transmission checks with public group-level numbers."""
import json
from pathlib import Path

e = globals().get("INPUT")
if e is None:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
d = e["data"]
n = d["randomized"]
a = d["early"]
b = d["later"]
assert sum(n) == 1501
f = a["information"]
info = 100 * f["observed_os_events"] / f["planned_os_events"]
assert round(info, 1) == f["printed_percent"]
print(f"Interim OS information events: {f['observed_os_events']}/{f['planned_os_events']} = {info:.6f}%")
assert a["grade5"]["printed_whole_pct"] == d["cn_translation"]["pct"] == d["news_translation_source"]["pct"]
assert a["grade5"]["role"] != d["cn_translation"]["fatal_label"] != d["news_translation_source"]["fatal_label"]
rate = lambda xs: [100 * x / nn for x, nn in zip(xs, n)]
early_pct = rate(a["grade5"]["counts"])
assert [round(x) for x in early_pct] == a["grade5"]["printed_whole_pct"]
print(f"2015 grade 5: {a['grade5']['counts']}; with randomized n only: {early_pct[0]:.6f}%, {early_pct[1]:.6f}%")
c = b["china_positive_control"]
assert all(x <= y for x, y in zip(c["at_least_possibly_related"], c["deaths_treatment_period"]))
print(f"2017 Chinese institution comparison: all treatment-period deaths {c['deaths_treatment_period']}; possibly related {c['at_least_possibly_related']}")
assert a["os"]["hr"] == b["os"]["hr"] and a["os"]["p"] != b["os"]["p"]
print(f"OS releases by median follow-up: {a['followup_median_months']} and {b['followup_median_months']} months")
