#!/usr/bin/env python3
"""Verify the frozen aggregate/origin package without contacting a source."""
from pathlib import Path
from urllib.parse import urlsplit
import hashlib
import json

p=Path(__file__).resolve().parent
def read(name):
    return json.loads((p/name).read_text(encoding="utf-8"))
s=read("sources.json")
data=read("inputs.json")
r=read("results.json")
assert len(set(x["id"] for x in s["sources"]))==len(s["sources"])==10
for source in s["sources"]:
    assert source["edition"] and source["locators"] and urlsplit(source["landing"]).scheme=="https"
    for v in source.get("verified_copies",[]):
        assert v["bytes"]>0 and len(v["sha256"])==64
        assert all(c in "0123456789abcdef" for c in v["sha256"])
assert r["neurology_1997"]["n3_sum"]==312
assert r["neurology_1997"]["smallest_deficit_under_integer_same_subset_mean_model"]==7
assert r["neurology_1997"]["pooled_sd_bands_overlap"]
assert len(r["arch_neurol_2000"]["table3_rows"])==9
assert r["domestic_2023"]["reference_reached"]=="10.12740/PP/45368"
a=r["journal_web_asset_comparison"]
assert a["same_sequence_equal_recorded_bytes_and_sha256"]==5
assert a["off_diagonal_comparisons"]==20 and a["off_diagonal_matches"]==0
assert a["negative_control_comparisons"]==20 and a["negative_control_matches"]==0
assert [a["old_domain_status"],a["current_publisher_domain_status"]]==[503,200]
for article in data["li2023"]["web_tables"]["assets_on_current_publisher_domain"]:
    assert len(article["captions"])==len(article["assets"])
    for size,h in article["assets"]:
        assert size>0 and len(h)==64 and all(c in "0123456789abcdef" for c in h)

digests={}
for n in ("report-zh.md","inputs.json","verify.py","results.json","sources.json","verify_sources.py"):
    b=(p/n).read_bytes()
    digests[n]={"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
print(json.dumps({"mode":"offline structural markers and frozen-file integrity", 
                  "source_ids":[x["id"] for x in s["sources"]],
                  "verified_public_copy_fingerprints":sum(len(x.get("verified_copies",[])) for x in s["sources"]),
                  "files":digests},sort_keys=True,indent=2,ensure_ascii=False))
