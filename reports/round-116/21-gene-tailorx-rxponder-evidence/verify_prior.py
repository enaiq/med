#!/usr/bin/env python3
"""Validate bounded originality manifest. Optional verification against local public index snapshots."""
import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path

root=Path(__file__).resolve().parent
data=json.loads((root/"prior.json").read_text(encoding="utf8"))
p=argparse.ArgumentParser()
p.add_argument("--snapshot-dir",type=Path,help="Optional local directory of public index snapshots")
args=p.parse_args()
hex64=re.compile(r"[a-f0-9]{64}")
repo=data["repository_scope"]
assert hex64.fullmatch(repo["fixed_pin"]) and hex64.fullmatch(repo["tree_json_sha256"])
assert repo["truncated"] is False and repo["entry_count"]==5375
assert all(hex64.fullmatch(x["blob"]) and x["match_count"]==0 for x in repo["checked_neighbor_reports"])
terms=data["identifier_search"]
assert len(set(terms))==11
assert len(data['existing_findings'])==2 and len(data['incremental_findings'])>=4
regex=re.compile(r"\b(?:"+"|".join(re.escape(t) for t in terms)+r")(?![.\w-])",re.I)
results={}
for item in data["offline_snapshots"]:
    assert hex64.fullmatch(item["sha256"]) and item["count"]>0
    if args.snapshot_dir:
        b=(args.snapshot_dir/item["filename"]).read_bytes()
        rows=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        hits=sum(bool(regex.search(" ".join(v for v in row.values() if isinstance(v,str)))) for row in rows)
        assert (hashlib.sha256(b).hexdigest(),len(rows),hits)==(item["sha256"],item["count"],item["matched_rows"])
    results[item["filename"]]=[item["count"],item["matched_rows"]]
manifest=json.loads((root/"sources.json").read_text(encoding="utf8"))
keys={x["key"] for x in manifest["sources"]}
assert len(keys)==len(manifest["sources"]) and len(keys)>=18
assert all(x["url"].startswith("https://") and ".pdf" not in x["url"] and "download" not in x["url"] for x in manifest["sources"])
print(json.dumps({"fixed_repo_pin":repo["fixed_pin"],"historical_neighbor_reports":len(repo["checked_neighbor_reports"]),"candidate_terms":len(terms),"source_entries":len(keys),"snapshot_checks":bool(args.snapshot_dir),"bounded_snapshot_results":results}, sort_keys=True,ensure_ascii=False))
