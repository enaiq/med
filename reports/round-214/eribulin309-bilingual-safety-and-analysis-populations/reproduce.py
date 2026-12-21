#!/usr/bin/env python3
"""Recheck only the published public aggregate counts and displayed medians."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

z = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
pct = lambda k, n: Decimal(k)*100/Decimal(n)
def whole(x):
    return int(x.quantize(Decimal("1"), rounding=ROUND_HALF_UP))
f = z["fatal"]
assert f["cn_fatal"] == f["platelet_display"]
assert f["platelet_eribulin_then_dacarbazine"] == f["platelet_display"][::-1]
assert f["platelet_display_order"] == f["arms"][::-1]
assert f["en_fatal"] != f["cn_fatal"]
counts = f["trial_death_publication"]
fr = [pct(x, n) for x, n in zip(counts["death_counts"], counts["n_safety"])]
assert [whole(x) for x in fr] == counts["whole_percent"] == f["en_fatal"]
print("Later Lancet distinct death counts:", [f"{v:.4f}%" for v in fr])

t = z["precursor"]
assert sum(x["enrolled"] for x in t["rows"]) == t["n_enrolled"] == 128
assert sum(x["week12_evaluable"] for x in t["rows"]) == 115
assert sum(x["week12_progression_free"] for x in t["rows"]) == 36
for x in t["rows"]:
    a = pct(x["enrolled"], t["n_enrolled"])
    b = pct(x["week12_progression_free"], x["week12_evaluable"])
    if "csco_en_percent" in x:
        assert whole(b) == x["csco_en_percent"]
    print(f"{x['name']}: enrollment {a:.4f}%; endpoint {b:.4f}%")

v = z["versions"]
assert [p-q for p, q in zip(v["primary"]["analysis_n"], v["fda"]["analysis_n"])] == [3, 3]
assert [a+b for a,b in zip(v["lps"]["analysis_n"], v["lms"]["analysis_n"])] == v["primary"]["analysis_n"]
def difference_and_outer_range(pair):
    a,b = [Decimal(w) for w in pair]
    delta = a-b
    return delta,delta-Decimal("0.10"),delta+Decimal("0.10")
for role in ("primary","fda","lps","lms"):
    diff,lo,hi = difference_and_outer_range(v[role]["os_median"])
    print(f"{role} printed median difference: {diff} months; open rounding range ({lo}, {hi})")
written = Decimal(v["media_primary_pair"]["displayed_absolute_gain"])
p, lo, hi = difference_and_outer_range(v["media_primary_pair"]["paired_median"])
assert written > hi and p == Decimal("2.0")
assert difference_and_outer_range(v["fda"]["os_median"])[0] == written
print("PASS")
