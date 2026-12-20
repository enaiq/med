#!/usr/bin/env python3
"""Offline alignment check of public-source locators, not a network retest."""
from pathlib import Path
from urllib.parse import urlparse
import json

folder=Path(__file__).resolve().parent
get=lambda n:json.loads((folder/n).read_text(encoding="utf-8"))
a=get("inputs.json")
s=get("sources.json")
b={v["id"]:v for v in s["entries"]}
assert len(b)==len(s["entries"])==8
assert a["baseline"]["commit"]==s["fixed_report_base"]
assert a["baseline"]["checked_markdowns"]==s["targeted_markdowns_checked"]
order=[("S1",a["deng_2018"]),("S2",a["lin_2020"]),("S3",a["mok_2004"]),
       ("S4",a["li_2021"]),("S5",a["bibliography"]["hong_kong_tang"]),
       ("S7",a["bibliography"]["instrument_original"])]
for k,v in order:
    assert b[k]["doi"]==v["doi"]
for v in b.values():
    u=urlparse(v["url"])
    assert u.scheme=="https" and not u.query and not u.fragment
    assert not any(t in u.path.lower() for t in ("/pdf", "download", "figure", "supplement", "attachment"))
    assert v["anchors"] and v["verified"]
for b0,k,val in [
  (a["deng_2018"],"source_ref_mok",21),
  (a["bibliography"]["hong_kong_tang"],"ref_to_mok",19),
  (a["bibliography"]["chinese_wu_review"],"ref_to_dubois",5),
]:
    assert b0[k]==val
assert a["bibliography"]["hong_kong_tang"]["repeat_alpha_and_reliabilities"]==a["mok_2004"]["alpha_and_reliabilities"]
assert a["bibliography"]["hong_kong_tang"]["fab_total_range"]==a["deng_2018"]["fab_bounds"]
print(json.dumps({
    "fixed_commit":s["fixed_report_base"],"landing_ids":sorted(b),"doi_links":len(order),
    "in_text_reference_roles":{"S1_to_S3":21,"S5_to_S3":19,"S6_to_S7":5},
    "matching_hong_kong_published_measurement_reliability_metrics":3,
    "mode":"offline ledger alignment; check cited public article locations for transcription",
},ensure_ascii=False,indent=2,sort_keys=True))
