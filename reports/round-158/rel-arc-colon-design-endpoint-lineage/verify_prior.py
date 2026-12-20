#!/usr/bin/env python3
"""Match exact identifiers/title fragments in public prior-list snapshots."""
import csv
import io
import json
import sys
from pathlib import Path

def main():
    folder = Path(sys.argv[1])
    cfg = json.loads(Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))
    all_reports = cfg["prior_repository"]["neighbor_check"]
    assert all(row["read_complete"] and (not row["hits"] or row.get("known_nonoverlapping_reference")) for row in all_reports)
    extra=cfg["prior_repository"]["target_extra_nearby_check"]
    assert all(row["read_complete"] and not row["hits"] for row in extra)
    out = {"fixed_repository":cfg["prior_repository"]["fixed_commit"], "neighbor_files_read":len(all_reports),"target_extra_nearby_reads":len(extra),"exact_references_separated":sum(bool(x.get("known_nonoverlapping_reference")) for x in all_reports),"catalogues":{},"partial_public_catalogue":cfg["partial_public_catalogue"]}
    for cat in cfg["catalogues"]:
        name = cat["snapshot"]
        rows = list(csv.DictReader(io.StringIO((folder/name).read_text(encoding="utf-8-sig"))))
        assert len(rows) == cat["expected_rows"], (name,len(rows))
        found = []
        for row in rows:
            searchable = " ".join([row.get(col,"") or "" for col in ("doi","title","paper_link")]).casefold()
            match = [term for term in cfg["keys"] if term.casefold() in searchable]
            if match:
                found.append({"terms":match,"title":row["title"], "id":row.get("doi") or row.get("paper_link")})
        out["catalogues"][name] = {"records":len(rows),"hits":found}
    print(json.dumps(out, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
