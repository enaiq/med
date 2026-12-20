#!/usr/bin/env python3
"""Offline checks of source-metadata completeness and frozen inputs/results."""
from pathlib import Path
from urllib.parse import urlsplit
import hashlib
import json
import re

p=Path(__file__).resolve().parent
def read(n):
    return json.loads((p/n).read_text(encoding="utf-8"))

i=read("inputs.json")
s=read("sources.json")
r=read("results.json")
assert set(i)=={"meta","doll","epic","cadres"}
assert set(i)==set(r)
sources=s["published_sources"]
assert len({x["id"] for x in sources})==len(sources)
for x in sources:
    u=urlsplit(x["landing"])
    assert u.scheme=="https" and u.netloc and not u.path.endswith(".pdf")
    assert x["locations"] and set(x["inputs"])<=set(i)
    if "original_pdf_sha256" in x:
        assert re.fullmatch("[0-9a-f]{64}",x["original_pdf_sha256"])
        assert x["original_pdf_bytes"]>0
assert set().union(*(set(x["inputs"]) for x in sources))==set(i)
assert r["meta"]["forests"]["fig4_cmai"]["arms"]==i["meta"]["cmai_text"]["counts"]
assert r["epic"]["matching_missing_entries"]==19
print(json.dumps({"type":"offline binding of transcribed public aggregates and source locators",
                  "source_ids":[x["id"] for x in sources],
                  "source_locator_count":sum(len(x["locations"]) for x in sources),
                  "recorded_pdf_fingerprints":sum("original_pdf_sha256" in x for x in sources),
                  "sha256":{n:hashlib.sha256((p/n).read_bytes()).hexdigest()
                            for n in ("sources.json","inputs.json","verify.py","results.json")}},
                 indent=2,sort_keys=True))
