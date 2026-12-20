#!/usr/bin/env python3
"""Read-back consistency check for recorded source locators only; no network."""
import json
from pathlib import Path
from urllib.parse import urlparse

here = Path(__file__).resolve().parent
load = lambda name: json.loads((here / name).read_text(encoding="utf-8"))
a = load("inputs.json")
b = load("sources.json")
by_id = {s["id"]:s for s in b["sources"]}
assert len(by_id) == len(b["sources"]) == 6
assert a["general"]["review_pin"] == b["fixed_commit"]
c = a["citation_chain"]
for sid, obj in [
    ("S1",a["stroke_2021"]),("S2",a["frailty_2020"]),("S3",c["nursing_review"]),
    ("S4",c["digital_paper"]),("S5",c["first_chinese_abstract"])
]:
    assert by_id[sid]["doi"] == obj["doi"]
for row in by_id.values():
    u = urlparse(row["url"])
    assert u.scheme == "https"
    assert not u.fragment and not u.query
    assert not any(x in u.path.lower() for x in ("/pdf", "/download", "supplement", "attachment"))
    assert row["location"] and row["verification"]
assert c["nursing_review"]["cites"] == by_id["S2"]["doi"]
assert c["stroke_cites_frailty"]["ref"] == 23
assert (c["digital_paper"]["ref_frailty"], c["digital_paper"]["ref_stroke"]) == (25,27)
assert c["nursing_review"]["table_1_ref"] == 43
print(json.dumps({
    "fixed_commit":b["fixed_commit"],
    "landing_pages":len(by_id),
    "doi_anchors":len(by_id)-1,
    "source_ids":sorted(by_id),
    "typed_study_references":{"S1_to_S2":[23],"S3_to_S2":[43],"S4_to_S1":[27],"S4_to_S2":[25]},
    "targeted_report_markdowns":b["targeted_chinese_neuro_and_update_markdowns_read"],
    "mode":"offline source ledger alignment; consult original article text to verify transcription"
},ensure_ascii=False,indent=2,sort_keys=True))
