#!/usr/bin/env python3
"""Validate input-to-citation coverage and integrity of the offline structure."""
import json
from pathlib import Path
from urllib.parse import urlparse
P=Path(__file__).parent
S=json.loads((P/"sources.json").read_text(encoding="utf-8"))
D=json.loads((P/"inputs.json").read_text(encoding="utf-8"))
A={s["id"]:s for s in S["sources"]}
assert len(A)==len(S["sources"])
for v in A.values():
    u=urlparse(v["url"])
    assert u.scheme=="https" and not u.path.lower().endswith((".pdf",".csv",".xlsx",".docx",".zip"))
    assert v["locators"] and v["role"]
    if "doi" in v:
        assert v["doi"].startswith("10.")
for key, ids in D["sources_for_inputs"].items():
    assert key in D and set(ids)<=set(A)
assert "Table 4" in " ".join(A["CN_MBT19"]["locators"])
assert "[56]" in " ".join(A["CN_NORM_NLM"]["locators"])
assert A["CN_MBT19"]["doi"]==A["NLM_MBT19"]["doi"]
assert A["CN_NORM19"]["doi"]==A["CN_NORM_NLM"]["doi"]
R=S["originality_check"]["repo"]
assert len(R["selected_text_paths"])==len(set(R["selected_text_paths"]))==36
assert R["recursive_tree_entries"]==7114 and not R["recursive_tree_truncated"]
print(json.dumps({"check":"offline source index and input linkage only","source_ids":sorted(A),
                  "source_ids_for_inputs":D["sources_for_inputs"],"table4_fields":len(D["table4"]),
                  "pinned_paths":R["recursive_tree_entries"],"pinned_texts_checked":len(R["selected_text_paths"])},
                 ensure_ascii=False,indent=2,sort_keys=True))
