#!/usr/bin/env python3
"""Check recorded original-source coverage and optionally hash three local public snapshots."""
import argparse, csv, hashlib, io, json, re
from pathlib import Path

here=Path(__file__).parent
P=json.loads((here/"prior.json").read_text())
S=json.loads((here/"sources.json").read_text())
a=argparse.ArgumentParser()
a.add_argument("--snapshot-dir",type=Path)
args=a.parse_args()
assert P["review_tree"]["truncated"] is False
assert all(not x["matched_ids"] for x in P["review_tree"]["neighbor_reports"])
assert all(re.fullmatch(r"[0-9a-f]{64}",d[1]) for d in P["snapshots"]["files"].values())
assert all(v["url"].startswith("https://") and "/download" not in v["url"] and not re.search(r"\.pdf(?:$|[?#])",v["url"],re.I) for v in S.values())
checks={}
if args.snapshot_dir:
    anchors=[re.compile(r"(?<![a-z0-9])"+re.escape(t)+r"(?![a-z0-9])",re.I) for t in P["explicit_ids"]]
    for name,(rows,sha) in P["snapshots"]["files"].items():
        b=(args.snapshot_dir/name).read_bytes()
        rr=list(csv.reader(io.StringIO(b.decode("utf-8-sig"),newline="")))[1:]
        mh=[i for i,row in enumerate(rr,1) if any(p.search(" ".join(row)) for p in anchors)]
        assert (len(rr),hashlib.sha256(b).hexdigest())==(rows,sha)
        assert not mh
        checks[name]={"rows":len(rr),"sha256":sha,"matching_rows":mh}
print(json.dumps({"fixed_head":P["review_head"],"entries":P["review_tree"]["entries"],"neighbor_reports":len(P["review_tree"]["neighbor_reports"]),"source_count":len(S),"cold_snapshots":checks},sort_keys=True,ensure_ascii=False))
