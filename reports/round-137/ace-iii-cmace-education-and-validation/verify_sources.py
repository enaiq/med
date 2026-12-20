#!/usr/bin/env python3
"""Check the locator list offline; optionally check locally held printed editions."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlparse

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--pan-edition",type=Path)
p.add_argument("--cma-2024-edition",type=Path)
p.add_argument("--cma-2025-edition",type=Path)
args=p.parse_args()
source_dir=Path(__file__).resolve().parent
load=lambda n:json.loads((source_dir/n).read_text(encoding="utf-8"))
s,d=load("sources.json"),load("inputs.json")
files={"pan_cmace":args.pan_edition,"cma2024":args.cma_2024_edition,"cma2025":args.cma_2025_edition}
out=[]
for x in s["entries"]:
    for k in ("url","official_issue","official_article","nlm","nih_fulltext"):
        if k in x:
            u=urlparse(x[k])
            assert u.scheme=="https" and u.netloc and not u.path.lower().endswith(".pdf")
    assert x["locator"]
    if "doi" in x: assert x["doi"].startswith("10.")
    entry={k:x[k] for k in ("id","doi","url","official_issue","official_article","nlm","nih_fulltext","locator") if k in x}
    if x["id"] in files:
        pin=x["edition"]
        assert len(bytes.fromhex(pin["sha256"]))==32 and pin["bytes"]>0
        entry["expected_local_edition"]=pin
        if files[x["id"]] is not None:
            b=files[x["id"]].read_bytes()
            entry["local_edition_verified"]=(len(b)==pin["bytes"] and hashlib.sha256(b).hexdigest()==pin["sha256"])
            assert entry["local_edition_verified"]
    out.append(entry)
assert len({x["id"] for x in out})==len(out)
assert d["national_formal"]["cn2025"]["references"]==[17,18]
assert d["national_formal"]["cn2024"]["references"]==[74,75]
assert sum(d["cmace2022"]["reported_n"].values())==716
print(json.dumps({"offline_manifest_checks":"pass","sources":out,
                  "scope":d["scope"],"prior_checks":s["prior_checks"]},ensure_ascii=False,indent=2,sort_keys=True))
