#!/usr/bin/env python3
"""Frozen source identity and locator coverage, fully offline."""
from json import loads,dumps
from hashlib import sha256
from pathlib import Path
from urllib.parse import urlsplit

here=Path(__file__).resolve().parent
raw={k:(here/k).read_bytes() for k in ("inputs.json","sources.json")}
a=loads(raw["inputs.json"])
m=loads(raw["sources.json"])
cat={s["tag"]:s for s in m["sources"]}
m0=a["MIND_original"]; t=a["MIND_relatives"]; cn=a["indirect_CN_anchor"]
pairs={
 "CN-GUIDE":cn["doi"],"TRANSITION-2018":cn["intermediary_doi"],"MIND-PILOT":m0["doi"],
 "MIND-REG":m0["registration"],"TANNER":t["tanner_original_doi"],"AMJAD":t["amjad_doi"],
 "MIND-S":t["distinct_followon_protocol_doi"],"XU-2026":a["direct_CN_team_Xu_2026"]["doi"]
}
assert cat.keys()==pairs.keys()
for k,v in pairs.items():
    rec=cat[k]; u=urlsplit(rec["landing"])
    assert v==rec["id"] and u.scheme=="https" and rec["anchors"]
    assert not u.fragment and not any(s in u.path.lower() for s in ("/download","/pdf/","/blobs/","/supplement"))
for k in ("CN-GUIDE","TRANSITION-2018","MIND-REG","AMJAD","MIND-S","XU-2026"):
    assert urlsplit(cat[k]["landing"]).path.endswith(pairs[k])
assert urlsplit(cat["MIND-PILOT"]["landing"]).path.endswith("S1064748114000049")
assert urlsplit(cat["TANNER"]["landing"]).path.endswith("S1064748114002279")
assert urlsplit(cat["MIND-S"]["registry_landing"]).path.endswith(t["distinct_followon_registry"])
layouts=cat["XU-2026"]["figures_observed"]
assert [(v["figure"],v["bytes"]) for v in layouts]==[(3,51575),(4,57091)]
assert all(len(v["sha256"])==64 for v in layouts)
assert len(m["scope"]["fixed_repo"]["commit"])==64
print(dumps({
 "audit":m["audit"],"identities":pairs,"anchor_keys":{k:sorted(r["anchors"]) for k,r in cat.items()},
 "mode":"offline identity and evidence-location checks",
 "fingerprint_sha256_inputs":{k:sha256(v).hexdigest() for k,v in raw.items()},
 "xu_original_figure_assets_checked":{f["figure"]:f["sha256"] for f in layouts}
},ensure_ascii=False,indent=2,sort_keys=True))
