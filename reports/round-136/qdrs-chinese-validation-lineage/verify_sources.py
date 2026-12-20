#!/usr/bin/env python3
"""Review locators offline, with optional checks of an already-held edition."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlparse

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--su-edition",type=Path)
args=p.parse_args()
here=Path(__file__).resolve().parent
read=lambda n:json.loads((here/n).read_text(encoding="utf-8"))
s,d=read("sources.json"),read("inputs.json")
rows=[]
for v in s["entries"]:
    for k in ("url","nih_fulltext","nlm","official_issue"):
        if k not in v:continue
        u=urlparse(v[k])
        assert u.scheme=="https" and u.netloc and not u.path.lower().endswith(".pdf")
    assert v["locator"]
    if "doi" in v:assert v["doi"].startswith("10.")
    record={k:v[k] for k in ("id","doi","url","nih_fulltext","nlm","official_issue","locator") if k in v}
    if v["id"]=="su2025":
        pin=v["edition"]
        assert len(bytes.fromhex(pin["sha256"]))==32 and pin["bytes"]>0
        record["expected_local_edition"]=pin
        if args.su_edition is not None:
            b=args.su_edition.read_bytes()
            record["provided_edition_exact_match"]=(len(b)==pin["bytes"] and hashlib.sha256(b).hexdigest()==pin["sha256"])
            assert record["provided_edition_exact_match"]
    rows.append(record)
assert len({x["id"] for x in rows})==len(rows)
assert d["consensus2025"]["ref"]==33 and sum(d["su2025"]["table1_n"])==366
print(json.dumps({"offline_manifest_checks":"pass","sources":rows,
                  "scope":d["scope"],"prior":s["prior"]},ensure_ascii=False,sort_keys=True,indent=2))
