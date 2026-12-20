#!/usr/bin/env python3
"""Offline identity and locator checks for the public evidence bundle."""
from hashlib import sha256
from json import dumps, loads
from pathlib import Path
from urllib.parse import urlsplit

p=Path(__file__).resolve().parent
payloads={n:(p/n).read_bytes() for n in ("inputs.json","sources.json")}
i,s=(loads(payloads[n]) for n in ("inputs.json","sources.json"))
reg=i["great"]
expected={"CHEN-2021":i["cn_meta_2021"]["doi"],"GREAT-RCT":reg["doi"],
          "GREAT-HTA":reg["hta_doi"],"GREAT-PROTOCOL":reg["protocol_doi"],
          "ISRCTN":reg["register"],"NIU-2010":i["niu2010"]["doi"],
          "KIM-2017":i["niu2010"]["kim_fig5_doi"],"QIAO-PREPRINT":i["qiao_preprint"]["doi"],
          "NPI":"10.1212/WNL.44.12.2308","COCHRANE-CR":"10.1002/14651858.CD013388.pub2"}
sources={item["id"]:item for item in s["sources"]}
assert sources.keys()==expected.keys()
for k,name in expected.items():
    r=sources[k]
    assert r["identifier"]==name
    u=urlsplit(r["landing"])
    assert u.scheme=="https" and len(r["anchors"]) and not u.fragment
    assert not any(word in u.path.lower() for word in ("/download","/pdf/","/supplement","/assets"))
    if k not in {"CHEN-2021","GREAT-HTA"}:
        assert u.path.rstrip("/").endswith(name)
assert urlsplit(sources["CHEN-2021"]["landing"]).path=="/hlxzz/article/abstract/20212421"
assert urlsplit(sources["GREAT-HTA"]["landing"]).path=="/hta/HTA23100"
assert len(s["repository_baseline"]["commit"])==64
pdf=sources["CHEN-2021"]["layout_observed"]
assert pdf["pdf_pages"]==5 and [o["embedded_object"] for o in pdf["forest_plots_on_print_p75"]]==[60,61,62]
assert len(pdf["sha256"])==64
print(dumps({
    "audit":s["audit"],
    "evidence_mode":"offline identity/locator validation, not a network or live publisher check",
    "original_landing_ids":expected,
    "recorded_chinese_publication_layout_digest":pdf["sha256"],
    "source_anchor_keys":{k:sorted(r["anchors"]) for k,r in sources.items()},
    "sha256":{n:sha256(b).hexdigest() for n,b in payloads.items()}
},sort_keys=True,ensure_ascii=False,indent=2))
