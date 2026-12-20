#!/usr/bin/env python3
"""Offline binding of the exact passages and the frozen aggregate outputs."""
import hashlib
import json
from pathlib import Path
from urllib.parse import urlsplit
p=Path(__file__).resolve().parent
def read(n): return json.loads((p/n).read_text(encoding="utf-8"))
q=read("sources.json"); i=read("inputs.json"); r=read("results.json")
a=q["sources"]
assert len({k["id"] for k in a})==len(a)
assert len({k["doi"] for k in a})==len(a)
for k in a:
    u=urlsplit(k["landing"])
    assert u.scheme=="https" and u.netloc and not u.path.endswith(".pdf")
    assert k["locators"]
    for path in k["inputs"]:
        v=i
        for dotted in path.split("."): v=v[dotted]
        assert v
assert i["upstream"]["n"]==200 and len(i["upstream"]["table6"])==9
assert r["source_scale"]["official_score_alpha_bounds"][0]>r["source_scale"]["reported_alpha_band"][1]
assert r["shanghai"]["n_consistency"]
print(json.dumps({"check":"locators and frozen aggregates, offline",
                  "source_ids":[s["id"] for s in a],
                  "locator_count":sum(len(s["locators"]) for s in a),
                  "sha256":{n:hashlib.sha256((p/n).read_bytes()).hexdigest()
                            for n in ["inputs.json","verify.py","results.json","sources.json"]}},
                 indent=2,sort_keys=True))
