#!/usr/bin/env python3
"""Validate offline links, source assignments and fingerprints, with no network."""
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import urlsplit


def read(name, argument):
    if len(sys.argv) == 3:
        return sys.argv[argument].encode("utf-8")
    return Path(__file__).with_name(name).read_bytes()

ss = read("sources.json",1)
dd = read("inputs.json",2)
sources,d = json.loads(ss),json.loads(dd)
rec = {r["id"]:r for r in sources["records"]}
assert len(rec)==len(sources["records"])
for r in rec.values():
    u = urlsplit(r["url"])
    assert u.scheme=="https" and u.netloc and r["where"]
    assert not any(k in u.path.lower() for k in ("/download","/attachment","/supplement",".pdf"))
    if r.get("doi"):
        assert r["doi"].startswith("10.")
    if r.get("nct"):
        assert u.path.endswith(r["nct"])
    assert all(isinstance(a,str) for a in r.get("anchors",[]))

for r in d.values():
    if isinstance(r,dict):
        assert r["source"] in rec
for key, id in (( "liu2026", "liu_article"),("lin2008","lin_ovid"),("hong_kong_followup","hk_article")):
    assert d[key]["source"]==id

l = d["liu2026"]
assert l["cited_validation"] in rec and l["preprint"] in rec
assert d["lin2008"]["abstract_source"] in rec
assert d["shi2026"]["reference_number_to_ren_2008"]==21
assert 525+408==l["abstract_n"]==933
field = [str(k[-1]) for k in l["continuous_table1"]]
assert set(field[:-1]).issubset(rec["liu_article"]["anchors"]) and f"{float(field[-1]):.3f}" in rec["liu_article"]["anchors"]
assert set(d["hong_kong_followup"]["mean_t0_t1_t2"]).issubset(rec["hk_article"]["anchors"])
assert d["hong_kong_registration"]["version_posted"] in rec["hk_registry"]["anchors"]
assert d["lin2008"]["original_item_count"] == 19
print(json.dumps(dict(scope="source locator and transcription integrity; offline only",
       source_ids=list(rec),date_checked_utc=sources["date_checked_utc"],
       prior_repo=sources["dedup"]["fixed_commit"],source_count=len(rec),
       inputs_sha256=hashlib.sha256(dd).hexdigest(),sources_sha256=hashlib.sha256(ss).hexdigest()),
       ensure_ascii=False,indent=2))
