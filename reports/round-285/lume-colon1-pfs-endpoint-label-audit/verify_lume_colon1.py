#!/usr/bin/env python3
"""Verify the printed LUME-Colon 1 source relationships."""
import json
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s = e["sources"]
c, a, h = (s[k] for k in ("cn", "article", "early_abstract"))
assert c["cited_doi"] == a["doi"]
assert a["registry_id"] == h["registry_id"] == e["trial"]["id"] == "NCT02149108"
assert c["body_endpoint_label"] == "DFS"
assert a["matched_endpoint_label"] == c["lead_endpoint_label"] == "PFS"
assert a["adjudication"] == "central review"
assert c["body_estimate"] == a["matched_estimate"]
assert c["body_estimate"]["printed_medians_months"] == h["central_pfs_medians_months"] == [1.5, 1.4]
assert c["os"] == a["os"] and a["os"]["medians_months"] == [6.4, 6.0]
assert h["os_medians_months"] == [6.4, 6.1]
assert sum(a["randomized_arms"]) == c["n_reported_overall"] == 768
assert a["randomized_arms"] == h["randomized_arms"] == [386, 382]
assert a["treated_arms"] == c["treated_arms"] == [384, 381]
assert sum(a["treated_arms"]) == 765
print("LUME-Colon 1: identical 1.5/1.4-month fields; Chinese body DFS, original central-review PFS.")
print("OS is aligned with the full report, and 768 randomized / 765 treated remain separate.")
