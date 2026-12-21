"""Recheck ELOQUENT-2 publication fields from public arm totals only."""
from decimal import Decimal
import json
from pathlib import Path
try:
    data = INPUT
except NameError:
    data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

e = data["event_label"]
o = data["outcome"]
assert sum(o["randomized"]) == 646
assert e["china_category_percents"] == e["contemporary_category_percents"]
assert e["threshold_relation"] == "at_least"
assert e["china_printed_patient_percent"] == e["contemporary_listing_threshold_percent"] == 15
lower = [max(vals) for vals in zip(*e["china_category_percents"].values())]
gap = [minimum - e["china_printed_patient_percent"] for minimum in lower]
assert lower == [25, 33] and gap == [10, 18]

c = o["citation"]
assert c["printed_e2_sentence_number"] == c["printed_e3_sentence_number"] == 74
assert c["bibliography_74_doi"] == data["sources"]["OS3"]["doi"]
assert c["source_e2_doi"] == data["sources"]["OS2"]["doi"] != c["bibliography_74_doi"]
os2 = o["final_E2"]
difference = Decimal(str(os2["median_os_months"][0])) - Decimal(str(os2["median_os_months"][1]))
assert difference == Decimal("8.7") and os2["p"] < os2["allocated_alpha"]
assert os2["median_os_months"] != c["same_paragraph_e3_median_os_months"]
print("randomized", sum(o["randomized"]), "category lower bounds", lower, "gap pp", gap)
print("cite [74]", c["bibliography_74_doi"], "ELOQUENT-2 final", c["source_e2_doi"], "OS difference months", difference)
