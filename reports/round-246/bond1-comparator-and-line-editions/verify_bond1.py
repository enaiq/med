"""Check BOND-1 group labels, numeric provenance, and edition wording."""
import json
from decimal import Decimal
from pathlib import Path

if "INPUT" not in globals():
    INPUT = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
f = INPUT["fields"]
c, print_v, html_v, original, fda = (f[k] for k in (
    "cn_syzl", "cn_wcjd_print", "cn_wcjd_html", "original", "fda_2004"))
assert c["actual_source_reference"] == "NEJM_BOND1"
assert c["literal_comparator"] == "化疗"
assert original["arm_order"] == fda["arm_order"] == ["cetuximab plus irinotecan", "cetuximab alone"]
assert original["n"] == fda["n"] == print_v["n"] == html_v["n"] == [218,111]
assert sum(original["n"]) == original["total"] == 329
assert fda["age_range"] == [26,84]
assert print_v["section_title_line"] == html_v["section_title_line"] == "二线"
assert print_v["body_line"] == "一线" and html_v["body_line"] == "二线"
for k in ("orr_pct", "orr_p", "ttp_months", "os_months", "os_p"):
    assert original[k] == c[k]
assert Decimal(original["ttp_p_bound"]) < Decimal(c["ttp_p_bound"])

print("BOND-1 randomized: cetuximab+irinotecan 218, cetuximab-alone 111, N=329.")
print("2019 review endpoint numbers match the original, but its literal comparator is 化疗.")
print("2010 section heading 二线 in both; body print 一线, publisher HTML 二线.")
