#!/usr/bin/env python3
"""Validate the bounded prior-search manifest; optionally check previously saved index snapshots."""
import json
import csv
import hashlib
import io
from argparse import ArgumentParser
from pathlib import Path


def run(d, snapshot_dir=None):
    meta = d["baseline"]
    assert len(meta["fixed_head"]) == 64 and not meta["truncated"]
    assert len(d["archive_neighbor_reports"]) >= 10
    assert all(len(r["sha"]) == 64 and r["exact_case_fields"] == 0 for r in d["archive_neighbor_reports"])
    assert len(d["exact_index_terms"]) == 9
    rows = d["snapshot_rows"]
    assert sum(x["rows"] for x in rows) == 944
    if snapshot_dir is not None:
        for x in rows:
            b = (snapshot_dir / x["snapshot"]).read_bytes()
            assert hashlib.sha256(b).hexdigest() == x["sha256"]
            txt = b.decode("utf-8-sig")
            assert len(list(csv.DictReader(io.StringIO(txt)))) == x["rows"]
            assert [key for key in d["exact_index_terms"] if key.lower() in txt.lower()] == x["exact_identifiers"]
    return {
        "fixed_head": meta["fixed_head"],
        "recursive_tree_items": meta["tree_items"],
        "read_adjacent_reports": len(d["archive_neighbor_reports"]),
        "marked_earlier_publication_records": len(d["web_check"]["matching_formal_prior"]),
        "snapshot_rows": sum(x["rows"] for x in rows),
        "exact_snapshot_matches": sum(len(x["exact_identifiers"]) for x in rows),
        "snapshots_validated_from_supplied_bytes": snapshot_dir is not None,
    }


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--prior", type=Path, default=Path(__file__).parent / "prior.json")
    p.add_argument("--snapshot-dir", type=Path)
    a = p.parse_args()
    d = json.loads(a.prior.read_text(encoding="utf-8"))
    print(json.dumps(run(d, a.snapshot_dir), indent=2, sort_keys=True))
