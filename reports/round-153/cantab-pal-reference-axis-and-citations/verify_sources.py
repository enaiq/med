#!/usr/bin/env python3
"""Verify offline that every input group resolves to its public citation and location."""
import json
from pathlib import Path
from urllib.parse import urlparse

d = Path(__file__).parent
S = json.loads((d / "sources.json").read_text(encoding="utf-8"))
D = json.loads((d / "inputs.json").read_text(encoding="utf-8"))
A = {row["id"]: row for row in S["sources"]}
assert len(A)==len(S["sources"])
for row in A.values():
    u=urlparse(row["url"])
    assert u.scheme=="https" and not u.path.lower().endswith((".pdf",".csv",".xlsx",".docx",".zip"))
    assert row["doi"].startswith("10.") and row["locators"] and row["scope"]
pairs = {key: D[key]["sources"] if key=="review" else [D[key]["source"]]
         for key in ("cai","mother","review","review_control_wiley","lee")}
assert set(D["source_ids"])=={identity for ids in pairs.values() for identity in ids}
for key,ids in pairs.items():
    assert set(ids)<=set(A)
repo=S["originality_check"]["repo"]
assert not repo["recursive_truncated"]
assert len(repo["selected_read"])==len(set(repo["selected_read"]))==26
for ident, locators in {"CGP22":("表1","[17]","[14]"),"HTA16":("Table 10","Table 12","Table 13"),
                        "WILEY18":("Table 2","Table 3"),"LEE13":("Results",)}.items():
    assert all(k in " ".join(A[ident]["locators"]) for k in locators)
print(json.dumps({"check":"offline citation-to-input structure only",
                  "input_to_publication_doi":{key:[A[x]["doi"] for x in ids] for key,ids in pairs.items()},
                  "publication_sources":len(A),
                  "source_ids":[a for a in sorted(A)],
                  "pinned_review_paths":repo["recursive_entries"],
                  "selected_pinned_texts":len(repo["selected_read"])},
                 ensure_ascii=False, indent=2, sort_keys=True))
