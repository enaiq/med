#!/usr/bin/env python3
"""Validate local source IDs, edition anchors, and the identities bound to the transcribed aggregates."""
import json
from pathlib import Path
from urllib.parse import urlparse

root=Path(__file__).resolve().parent
book=json.loads((root/"sources.json").read_text(encoding="utf-8"))
data=json.loads((root/"inputs.json").read_text(encoding="utf-8"))
report=(root/"report-zh.md").read_text(encoding="utf-8")
sources=book["sources"]
by_id={x["id"]:x for x in sources}
assert len(sources)==len(by_id)==12
for i,x in by_id.items():
    u=urlparse(x["url"])
    assert u.scheme=="https" and u.netloc and not u.username and not u.password and not u.fragment
    assert not u.path.lower().endswith((".pdf",".xlsx",".zip",".jpg",".png"))
    assert not u.query or (i=="GA20" and u.query=="id=10.1371/journal.pone.0242233")
    assert x["url"] in report and x["position"] and x["published_fields"]

rows={(a["edition"],a["ref_number"]):a for a in data["published_guideline_claims"] if a["ref_number"] is not None}
expected={(2010,6):(2889,2892,"OS05",["88","76"]),
          (2010,7):(2889,2892,"ZHOU09",["72.5","90.0"]),
          (2022,65):(426,437,"OS05",["78","90"]),
          (2022,66):(426,437,"PK14",["72.5","90"]),
          (2024,80):(721,732,"GA20",None)}
assert set(rows)==set(expected)
for k,(p,q,id,n) in expected.items():
    got=rows[k]
    assert (got["page"],got["table_of_references_page"],got["ref_id"],got["numbers"])==(p,q,id,n)
    assert by_id[id]["doi"] in report
    assert str(p) in report and str(q) in report

roles=data["instrument_roles"]
a,b,c=(roles[k] for k in ("Hsieh2007_Smith_SDMT","Galvin2020_NSCT","OS05_WAIS_R_DS"))
assert a["directions"]==["symbol_to_digit"] and a["ceiling"]==110 and a["digit_min"]==1
assert b["directions"]==["digit_to_symbol","symbol_to_digit"] and b["ceiling"]==70 and b["digit_min"]==0
assert c["directions"]==["digit_to_symbol"] and c["modes"]==["written"]
assert {a["duration_s"],b["duration_s"],c["duration_s"]}=={90}
assert data["OS05_Table2"]["source_print_page"]==1142
assert book["dedup"]["read_files"]==book["dedup"]["target_files"]==494
assert book["dedup"]["followup_exact_2024_Galvin"]["read_files"]==204
assert book["prior_check"]["same_exact_fields_visible"]==0
assert report.rstrip().rfind("## 证据边界")>report.rfind("verify_sources.py")

print(json.dumps({
    "anchors":[{"edition":edition,"reference":ref,"text_page":p,"references_page":q,"source":id}
             for (edition,ref),(p,q,id,n) in sorted(expected.items())],
    "local_source_ids":sorted(by_id),
    "exact_source_roles":["Smith SDMT","Galvin NSCT","WAIS-R Digit Symbol"],
    "pinned_catalogue":book["dedup"]["pinned_commit"],"target_repository_files_read":494,
    "targeted_cross_check_files_read":204
},ensure_ascii=False,sort_keys=True,indent=2))
