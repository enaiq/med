#!/usr/bin/env python3
"""Verify the published scope labels, action dates, and age denominators."""
import json
from datetime import date
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s = e["sources"]
c, l, a, u, r, f = (s[k] for k in ("china_consensus", "lancet_2014", "author_age_2018", "fda_us_action_2014", "fda_author_account", "fda_older_population"))
assert c["cites_trial_doi"] == l["doi"]
assert e["trial"]["id"] == l["registry_id"] == a["registry_id"] == "NCT01168973"
assert sum(l["n_randomized"]) == 1253 and l["n_randomized"] == [628, 625]
assert [x + y for x, y in zip(a["n_age_lt_65"], a["n_age_gte_65"])] == l["n_randomized"]
assert [f["age_gte_65_count"], f["denominator"]] == [a["n_age_gte_65"][0], l["n_safety"][0]]
pct = lambda x, y: Decimal(100) * Decimal(x) / Decimal(y)
one = pct(f["age_gte_65_count"], f["denominator"])
all_ = pct(sum(a["n_age_gte_65"]), sum(l["n_randomized"]))
assert one.quantize(Decimal("0.1"), ROUND_HALF_UP) == Decimal("37.8")
assert all_.quantize(Decimal("0.1"), ROUND_HALF_UP) == Decimal("36.3")
assert int(one.quantize(Decimal("1"), ROUND_HALF_UP)) == f["printed_integer_percent"] == c["printed_older_percent"] == 38
assert int(all_.quantize(Decimal("1"), ROUND_HALF_UP)) == 36
event = date.fromisoformat(u["us_approval_date"])
assert event == date.fromisoformat(r["us_approval_date"]) == date(2014, 12, 12)
assert c["printed_us_nsclc_approval_month"] == "2014-10"
assert event.isoformat()[:7] == "2014-12"
print("REVEL: Chinese source 2014-10; FDA US NSCLC action 2014-12-12.")
print("Age at least 65: 237/627 = 37.8% (combination arm, as treated); 455/1253 = 36.3% (both randomized arms).")
