"""Recheck displayed public DANUBE and Study 1108 group aggregates."""
import json
from pathlib import Path
from datetime import date
from calendar import monthrange
from decimal import Decimal as D, ROUND_HALF_UP

try:
    obj = INPUT
except NameError:
    obj = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def rounded(val, place):
    return val.quantize(D(place), rounding=ROUND_HALF_UP)

def percent(k, n):
    return D(100) * D(k) / D(n)

d = obj["danube"]
assert sum(d["global_randomized"]) == d["global_report_total"] == 1032
delta_n = d["public_registration_actual_enrollment"] - d["global_report_total"]
start = date.fromisoformat(d["last_global_randomization"])
end = date.fromisoformat(d["cutoff"])
m = (end.year - start.year) * 12 + end.month - start.month - (end.day < start.day)
y, m0 = divmod(start.year * 12 + start.month - 1 + m, 12)
ann = date(y, m0 + 1, min(start.day, monthrange(y, m0 + 1)[1]))
days = (end - ann).days
q1, q3 = map(D, d["publication_iqr_months"])
median = D(d["publication_median_months"])
followup_delta = median - D(d["meeting_shortest_months"])
assert (delta_n, m, days, followup_delta) == (94, 34, 6, D("7.2"))
assert D(m) < q1 < median < q3
print(f"Global randomized={d['global_report_total']}; enrolment count difference={delta_n}")
print(f"Last randomization to cut-off: {m} complete calendar months + {days} days; median–minimum={followup_delta} months")

for e in d["endpoints"]:
    printed = e["abstract_p"]
    assert rounded(D(e["ESMO_p"]), printed) == D(printed)
    lo, hi = map(D, e["HR_CI"])
    assert lo < 1 < hi
    print(f"{e['comparison']}: {e['ESMO_p']} displays as {printed}; control n={e['n'][1]}")

s = obj["study1108"]
dom = percent(s["domestic_irAE_interrupted_n"], s["domestic_n"])
ref = percent(s["original_TRAE_discontinuation_n"], s["original_n"])
assert rounded(dom, "0.0") == D("1.0")
assert rounded(ref, "0.0") == D(s["original_TRAE_discontinuation_percent"]) == D(s["domestic_irAE_interrupted_display_percent"])
for k, p in s["other_aggregate"].values():
    assert rounded(percent(k, s["original_n"]), "0.0") == D(p)
print(f"Study 1108, 191-denominator checks: {dom:.8f}% vs {ref:.8f}%; one decimal {dom:.1f}% vs {ref:.1f}%")
