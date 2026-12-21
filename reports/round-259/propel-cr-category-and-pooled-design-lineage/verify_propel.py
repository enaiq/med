"""Verify published PROPEL rounding and the matching pooled outcome vector."""
from decimal import Decimal, ROUND_HALF_UP
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def pct(k, n, place="1"):
    return (Decimal(100 * k) / n).quantize(Decimal(place), rounding=ROUND_HALF_UP)

s = evidence["reported"]
j = s["jco"]
cn = s["chinese_consensus"]
assert j["enrolled"] == cn["text_enrolled"] == 115
assert j["treated"] == cn["table_cases"] == 111
assert j["evaluable"] == 109 and pct(j["response"], j["evaluable"]) == j["whole_percent"] == Decimal(cn["orr_display"])
assert j["reported_complete_response_count"] + j["partial_response_count"] == j["response"]
cat = s["followup_propel_categories"]
assert pct(j["reported_complete_response_count"], j["evaluable"]) == cat["CR"] + cat["CRu"] == cn["cr_field"] == 11
assert pct(j["partial_response_count"], j["evaluable"]) == cat["PR"] == cn["pr_field"] == 18
assert all(pct(row["n"], cn["table_cases"], ".1") == Decimal(row["percent"]) for row in cn["histology"])
early = s["asco_earlier"]
assert pct(early["response"], early["evaluable"]) == early["orr_percent"] == 27
p, t = s["aggregate_author"], s["aggregate_submission"]
assert len(p["trials"]) == 4 and all(x[2] == "single-arm" for x in p["trials"])
assert all(p[k] == t[k] for k in ("evaluable", "response", "orr_percent", "medians_months"))
assert pct(p["response"], p["evaluable"], ".1") == Decimal(p["orr_percent"])
print("PROPEL: 29/109 -> 27%; 32/109 -> 29%; CR 10% + CRu 1% -> 11% as displayed")
print("Pooled: 90/221 -> 40.7%, four single-arm studies")
