#!/usr/bin/env python3
"""Offline check of provenance indices and formal landing-page manifest."""
from pathlib import Path
import argparse,csv,hashlib,io,json,re
root=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--snapshot-dir",type=Path)
args=p.parse_args()
d=json.loads((root/"prior.json").read_text(encoding="utf-8"))
repo=d["repository_scope"]
assert re.fullmatch(r"[0-9a-f]{64}",repo["fixed_pin"]) and re.fullmatch(r"[0-9a-f]{64}",repo["public_tree_response_sha256"])
assert repo["entry_count"]==6205 and repo["truncated"] is False and repo["path_target_match"]==[]
assert len(repo["checked_neighbor_reports"])==8
assert all(re.fullmatch(r"[0-9a-f]{64}", x["sha256"]) and x["utf8_bytes"]>0 and x["bounded_token_hits"]==0
           for x in repo["checked_neighbor_reports"])
terms=d["identifier_search"]
assert len(terms)==37
ix=re.compile(r"(?<![\w.])(?:"+"|".join(map(re.escape,terms))+r")(?![\w.-])",re.I)
counts={}
for x in d["offline_snapshots"]:
    if args.snapshot_dir:
        b=(args.snapshot_dir/x["filename"]).read_bytes()
        rows=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
        hits=sum(any(ix.search(v) for v in row.values() if isinstance(v,str)) for row in rows)
        assert (len(rows),hashlib.sha256(b).hexdigest(),hits)==(x["count"],x["sha256"],x["matched_rows"])
    counts[x["filename"]]=[x["count"],x["matched_rows"]]
manifest=json.loads((root/"sources.json").read_text(encoding="utf-8"))["sources"]
assert len(manifest)==len({x["key"] for x in manifest})==25
assert all(x["url"].startswith("https://") and ".pdf" not in x["url"].lower() and "/api/" not in x["url"].lower() and "download" not in x["url"].lower() for x in manifest)
print(json.dumps({"fixed_pin":repo["fixed_pin"],"tree_entries":repo["entry_count"],"checked_neighbor_reports":len(repo["checked_neighbor_reports"]),"identifier_count":len(terms),"snapshot_counts":counts,"rechecked_snapshot_bytes":args.snapshot_dir is not None,"source_landing_pages":len(manifest)},ensure_ascii=False,sort_keys=True))
