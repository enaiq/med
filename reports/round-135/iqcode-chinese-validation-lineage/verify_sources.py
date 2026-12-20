#!/usr/bin/env python3
"""Offline locator and optional already-held edition verification."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import urlparse

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--cma-edition",type=Path)
p.add_argument("--ding-edition",type=Path)
args=p.parse_args()
base=Path(__file__).resolve().parent
load=lambda key:json.loads((base/key).read_text(encoding="utf-8"))
data=load("inputs.json")
src=load("sources.json")
given={"cma2025":args.cma_edition,"ding2018":args.ding_edition}
out=[]
for x in src["articles"]:
    u=urlparse(x["url"])
    assert u.scheme=="https" and u.netloc and x["locator"]
    assert not u.path.lower().endswith(".pdf") and "/pdf/" not in u.path.lower()
    assert x["doi"].startswith("10.")
    entry={k:x[k] for k in ("id","doi","url","locator")}
    for k in ("official_issue","repository_landing","nlm","nih_fulltext"):
        if k in x:
            g=urlparse(x[k])
            assert g.scheme=="https" and g.netloc and not g.path.lower().endswith(".pdf")
            entry[k]=x[k]
    if x["id"] in given:
        want=x["edition_pdf"]
        assert len(bytes.fromhex(want["sha256"]))==32 and want["bytes"]>0
        entry["edition_pdf_expected"]=want
        if given[x["id"]] is not None:
            b=given[x["id"]].read_bytes()
            entry["local_edition_verified"]=(len(b)==want["bytes"] and hashlib.sha256(b).hexdigest()==want["sha256"])
            assert entry["local_edition_verified"]
    out.append(entry)
assert len({r["id"] for r in out})==len(out)
assert data["cma2025"]["ref"]==32 and data["bmjopen2024"]["ref"]==51
assert data["li2012"]["n"]["mci_fn"]+data["li2012"]["n"]["mci_fi"]==data["li2012"]["n"]["mci_total"]
assert sum(data["ding2018"]["n"])==394
print(json.dumps({"offline_manifest_checks":"pass","scope":data["scope"],"sources":out,
                  "prior_checks":src["prior_checks"]},indent=2,sort_keys=True,ensure_ascii=False))
