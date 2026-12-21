"""Validate the paper-to-source record and arithmetic from the included evidence."""
import json
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

s = evidence["sources"]
trial = evidence["trial"]
assert trial["nct"] == "NCT02950051"
assert s["cn2023"]["linked_doi"] == s["highlight"]["doi"]
assert s["cn2023"]["attributed_trial_result_outlet"] == s["highlight"]["venue"]
assert s["highlight"]["publication_type"] == "Research Highlight"
assert s["highlight"]["cited_trial_report_venue"] == s["nejm"]["venue"]
assert s["hemasphere"]["bibliographic_reference_doi"] == s["nejm"]["doi"] == trial["first_report_doi"]
assert s["lancet"]["doi"] == trial["four_year_report_doi"]
r = s["lancet"]
assert s["cn2023"]["arm_counts"] == r["arm_counts"]
assert sum(r["arm_counts"]) == r["randomized"] == evidence["calculated"]["sum_arm_counts"] == 926
assert s["cn2026"]["reported_randomized"] == s["hemasphere"]["reported_randomized"] == s["hemasphere"]["table_total"] == r["screened"] == 1080
assert r["screened"] - r["randomized"] == evidence["calculated"]["screened_minus_randomized"] == 154
print("publication roles: Research Highlight / Original trial report")
print("four randomized arms: 229 + 237 + 229 + 231 = 926")
print("screened minus randomized: 1080 - 926 = 154")
