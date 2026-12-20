#!/usr/bin/env python3
"""Verify the fixed tree scope and optional public-index snapshots, offline."""
import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path

root = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument("--snapshot-dir", type=Path)
args = p.parse_args()
d = json.loads((root / "prior.json").read_text(encoding="utf-8"))
repo = d["repository_scope"]
assert re.fullmatch(r"[0-9a-f]{64}",repo["fixed_pin"])
assert repo["entry_count"] == 6021 and repo["truncated"] is False and repo["path_target_match"] == []
assert all(re.fullmatch(r"[0-9a-f]{64}", x["sha256"]) and x["utf8_bytes"] > 0 and x["bounded_token_hits"] == 0
           for x in repo["checked_neighbor_reports"])
terms = d["identifier_search"]
ix = re.compile(r"(?<![\w.])(?:" + "|".join(map(re.escape,terms)) + r")(?![\w.-])",re.I)
counts = {}
for s in d["offline_snapshots"]:
    if args.snapshot_dir:
        b = (args.snapshot_dir / s["filename"]).read_bytes()
        row = list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        hits = sum(any(ix.search(v) for v in a.values() if isinstance(v,str)) for a in row)
        assert (hashlib.sha256(b).hexdigest(), len(row), hits) == (s["sha256"], s["count"],s["matched_rows"])
    counts[s["filename"]] = [s["count"],s["matched_rows"]]
manifest = json.loads((root / "sources.json").read_text(encoding="utf-8"))["sources"]
assert len(manifest)==len({x["key"] for x in manifest})==19
assert all(x["url"].startswith("https://") and ".pdf" not in x["url"].lower() and
           "/api/" not in x["url"].lower() and "download" not in x["url"].lower() for x in manifest)
print(json.dumps({"fixed_pin":repo["fixed_pin"],"tree_entries":repo["entry_count"],
    "neighbor_reports":len(repo["checked_neighbor_reports"]),"index_identifiers":len(terms),
    "checked_snapshot_bytes":bool(args.snapshot_dir),"bounded_snapshot_results":counts,
    "source_landing_pages":len(manifest)},ensure_ascii=False,sort_keys=True))
