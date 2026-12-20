#!/usr/bin/env python3
"""Offline locator/manifest checks; optional checks of previously obtained editions."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlparse

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--hong-edition",type=Path)
p.add_argument("--lin-edition",type=Path)
args=p.parse_args()
base=Path(__file__).resolve().parent
load=lambda f:json.loads((base/f).read_text(encoding="utf-8"))
src, data=load("sources.json"),load("inputs.json")
provided={"hong2018":args.hong_edition,"lin2022":args.lin_edition}
entries=[]
for item in src["articles"]:
    parsed=urlparse(item["url"])
    assert parsed.scheme=="https" and parsed.netloc and item["locator"]
    assert "/PDF/" not in parsed.path and "/pdf/" not in parsed.path and not parsed.path.lower().endswith(".pdf")
    entry={"id":item["id"],"locator":item["locator"],"url":item["url"]}
    if "doi" in item:
        assert item["doi"].startswith("10.") and "/" in item["doi"]
        entry["doi"]=item["doi"]
    if item["id"] in provided:
        expectation=item["edition_pdf"]
        assert len(bytes.fromhex(expectation["sha256"]))==32 and expectation["bytes"]>0
        entry["edition_pdf_expected"]=expectation
        if provided[item["id"]] is not None:
            raw=provided[item["id"]].read_bytes()
            entry["supplied_edition_verified"]=(len(raw)==expectation["bytes"] and hashlib.sha256(raw).hexdigest()==expectation["sha256"])
            assert entry["supplied_edition_verified"]
    entries.append(entry)
assert len({x["id"] for x in entries})==len(entries)
assert data["scope"]["locally_read_candidate_reports"]==src["prior_check"]["local_candidate_count"]
assert sum(data["hong"]["subgroup_n"])==data["hong"]["case_n"]
assert data["propagation"]["review_ref"]==16
print(json.dumps({"offline_manifest_checks":"pass","sources":entries,"local_baseline":data["scope"],"previous_checks":src["prior_check"]},
                 ensure_ascii=False,indent=2,sort_keys=True))
