#!/usr/bin/env python3
"""Check pinned prior audit inputs, if provided locally; produce scoped counts."""
import argparse
from pathlib import Path
import csv
import hashlib
import json
import re

P = Path(__file__).resolve().parent


def keys_in_text(text, keys):
    return {k: bool(re.search(r"(?<![0-9a-z])"+re.escape(k.casefold())+r"(?![0-9a-z])",text.casefold())) for k in keys}


def main():
    a=argparse.ArgumentParser()
    a.add_argument("--catalogue-dir", type=Path)
    a.add_argument("--repo-tree", type=Path)
    a.add_argument("--repo-report-dir", type=Path)
    opts=a.parse_args()
    p=json.loads((P/"prior.json").read_text(encoding="utf-8"))
    keys=p["searched_exact_keys"]
    out={"pins":p["repo"]["commit"],"catalogues":{},"manually_recorded_report_count":len(p["repo"]["adjacent_manually_read"])}
    if opts.catalogue_dir:
        for label,spec in p["catalogues"].items():
            b=(opts.catalogue_dir/label).read_bytes()
            assert hashlib.sha256(b).hexdigest()==spec["sha256"], label
            rows=list(csv.reader(b.decode("utf-8-sig").splitlines()))[1:]
            assert len(rows)==spec["rows"], (label,len(rows))
            all_k={k:0 for k in keys}
            for r in rows:
                for k,found in keys_in_text(" ".join(r),keys).items():
                    all_k[k]+=int(found)
            assert all(v==0 for v in all_k.values()), (label,all_k)
            out["catalogues"][label]={"rows":len(rows),"literal_hits":all_k}
    if opts.repo_tree:
        t=json.loads(opts.repo_tree.read_text(encoding="utf-8"))
        assert t["sha"]==p["repo"]["commit"] and not t["truncated"]
        paths=[r["path"].casefold() for r in t["tree"]]
        assert len(paths)==p["repo"]["recursive_entries"]
        counts={name:sum(name in v for v in paths) for name in p["repo"]["exact_path_key_checks"]}
        assert counts==p["repo"]["exact_path_key_checks"]
        out["tree_literal_path_counts"]=counts
    if opts.repo_report_dir:
        for r in p["repo"]["adjacent_manually_read"]:
            b=(opts.repo_report_dir/r["path"]).read_bytes()
            blob=hashlib.sha256(("blob "+str(len(b))+"\0").encode()+b).hexdigest()
            assert blob == r["git_blob"], r["path"]
            needles=keys+["ASTEC","SENTOR","Panici"]
            found=sum(any(keys_in_text(line,needles).values()) for line in b.decode().splitlines())
            assert found == r["matching_lines"], (r["path"],found)
        out["verified_adjacent_reports"]=len(p["repo"]["adjacent_manually_read"])
    print(json.dumps(out,indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()
