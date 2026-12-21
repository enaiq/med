#!/usr/bin/env python3
"""Compare the reported TH3RESA confidence-interval fields."""
import json
from decimal import Decimal
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s = e["sources"]
c, a, p = (s[k] for k in ("csco", "original_pfs", "previous_review"))
assert c["cited_original_doi"] == a["doi"]
assert [label for _, label in c["trial_labels_by_location"]] == ["HT2RESA", "HT3RESA", "HT3RESA", e["trial"]["name"]]
assert e["trial"]["id"] == a["id"] == s["identity_followup"]["id"] == "NCT01419197"
assert sum(e["trial"]["randomized_arms"]) == e["trial"]["total_randomized"] == 602
assert c["pfs_medians_months"] == a["pfs_medians_months"] == p["pfs_medians_months"] == [6.2, 3.3]
assert c["pfs_hr"] == a["pfs_hr"] == p["pfs_hr"] == 0.528
assert c["pfs_p_less_than"] == a["pfs_p_less_than"] == p["pfs_p_less_than"] == 0.0001
assert c["pfs_ci95"] == p["pfs_ci95"] == [0.442, 0.661]
assert a["pfs_ci95"] == [0.422, 0.661]
assert Decimal(str(c["pfs_ci95"][0])) - Decimal(str(a["pfs_ci95"][0])) == Decimal("0.020")
print("TH3RESA: interval lower bounds 0.442 (CSCO and 2014 review) vs 0.422 (primary), difference 0.020.")
