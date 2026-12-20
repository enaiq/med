#!/usr/bin/env python3
"""Validate the offline input-to-publication ledger (not an online source scraper)."""
import json
from urllib.parse import urlparse
from pathlib import Path
p=Path(__file__).parent
S=json.loads((p/"sources.json").read_text(encoding="utf-8"))
D=json.loads((p/"inputs.json").read_text(encoding="utf-8"))
A={a["id"]:a for a in S["sources"]}
assert len(A)==len(S["sources"])
for obj in A.values():
    u=urlparse(obj["url"])
    assert u.scheme=="https" and not u.path.lower().endswith((".pdf",".zip",".xlsx",".csv",".docx"))
    assert obj["locators"] and obj["role"]
    if "doi" in obj: assert obj["doi"].startswith("10.")
for key,ids in D["sources_for_inputs"].items():
    assert key in D and set(ids)<=set(A)
assert A["ZHANG08"]["doi"]==A["ZHANG08DOI"]["doi"]
assert A["CHENG11"]["doi"]==A["NLMCHENG11"]["doi"]
for field,loc in [("NIE26","[8]"),("CAP25","[9]"),("SHEN21","表2")]:
    assert loc in " ".join(A[field]["locators"])
P=S["originality_check"]["pinned_repo"]
assert len(P["selected_sha_pinned_full_text_reads"])==len(set(P["selected_sha_pinned_full_text_reads"]))==40
assert P["tree_entries"]==7161 and not P["tree_truncated"]
print(json.dumps({"check":"offline input-to-citation structure only","source_ids_for_inputs":D["sources_for_inputs"],
                  "record_count":len(A),"pinned_tree_paths":P["tree_entries"],"pinned_texts":len(P["selected_sha_pinned_full_text_reads"])},
                 ensure_ascii=False,indent=2,sort_keys=True))
