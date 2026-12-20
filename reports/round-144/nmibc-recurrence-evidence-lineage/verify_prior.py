#!/usr/bin/env python3
"""Offline structure check for the recorded bounded prior search and source ledger."""
import argparse
import json
import re
from pathlib import Path
from urllib.parse import urlparse

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--prior",default="prior.json")
    ap.add_argument("--sources",default="sources.json")
    ap.add_argument("--data",default="source-values.json")
    args=ap.parse_args()
    j=json.loads(Path(args.prior).read_text(encoding="utf8"))
    s=json.loads(Path(args.sources).read_text(encoding="utf8"))
    data=json.loads(Path(args.data).read_text(encoding="utf8"))
    ishash=lambda z: re.fullmatch(r"[0-9a-f]{64}",z) is not None
    assert j["baseline"]["recursive_path_rows"]==6665 and not j["baseline"]["truncated"]
    assert ishash(j["baseline"]["commit"]) and ishash(j["baseline"]["tree_response_sha256"])
    assert len(set(j["exact_index_terms"]))==18
    assert len(j["neighbors"])==len({r["path"] for r in j["neighbors"]})==25
    assert all(ishash(row["sha"]) and row["read_chars"]>0 and not row["detected_terms"] for row in j["neighbors"])
    assert [q["rows"] for q in j["snapshots"]]==[500,418,26]
    assert all(ishash(row["sha256"]) and not row["exact_identifiers"] for row in j["snapshots"])
    ids=[r["id"] for r in s]
    assert len(ids)==len(set(ids))
    for r in s:
        u=urlparse(r["official_url"])
        assert u.scheme=="https" and u.hostname and not u.path.lower().endswith((".pdf",".doc",".zip")) and not u.fragment
        assert r["location"] and r["source"]
    claimed={sid for field in data.values() if isinstance(field,dict) for sid in field["source_ids"]}
    assert claimed <= set(ids)
    print(json.dumps({"baseline":j["baseline"]["commit"],"neighbor_texts_reviewed":len(j["neighbors"]),
                      "prior_snapshots":[row["rows"] for row in j["snapshots"]],"exact_keys":len(j["exact_index_terms"]),
                      "public_landing_records":len(s),"data_linked_landing_records":len(claimed),
                      "unresolved_leads":len(j["scoped_web"]["unresolved"]),"scope":"recorded evidence sets only"},
                    ensure_ascii=False,sort_keys=True,indent=2))

if __name__=="__main__":
    main()
