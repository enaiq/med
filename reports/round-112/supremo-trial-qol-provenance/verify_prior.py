#!/usr/bin/env python3
"""Replay the exact-match snapshot and optional prior-repository verification."""
import argparse, csv, hashlib, json, re
from pathlib import Path

D=Path(__file__).resolve().parent


def find_count(lines,word):
    w=re.compile(r"(?<![a-z0-9])"+re.escape(word.casefold())+r"(?![a-z0-9])")
    return sum(bool(w.search(x.casefold())) for x in lines)


def main():
    a=argparse.ArgumentParser()
    a.add_argument("--catalogue-dir",type=Path)
    a.add_argument("--tree",type=Path)
    a.add_argument("--adjacent-reports-dir",type=Path)
    args=a.parse_args()
    p=json.loads((D/"prior.json").read_text())
    out={"pinned_commit":p["repo"]["pin"],"catalogues":{}}
    if args.catalogue_dir:
        for n,v in p["catalogues"].items():
            b=(args.catalogue_dir/n).read_bytes()
            assert hashlib.sha256(b).hexdigest()==v["sha256"],n
            rs=[" ".join(x) for x in csv.reader(b.decode("utf-8-sig").splitlines())][1:]
            assert len(rs)==v["rows"],n
            counts={k:find_count(rs,k) for k in p["keys"]}
            assert all(x==p["literal_hits_per_key_per_catalogue"] for x in counts.values()),n
            out["catalogues"][n]={"rows":len(rs),"literal_counts":counts}
    if args.tree:
        t=json.loads(args.tree.read_text())
        assert t["sha"]==p["repo"]["pin"] and not t["truncated"] and len(t["tree"])==p["repo"]["tree_entries"]
        out["tree_entries"]=len(t["tree"])
    if args.adjacent_reports_dir:
        for r in p["repo"]["adjacent_reports"]:
            b=(args.adjacent_reports_dir/r["path"]).read_bytes()
            git=hashlib.sha256(f"blob {len(b)}\0".encode()+b).hexdigest()
            assert git==r["blob"],r["path"]
        out["adjacent_reports_byte_verified"]=len(p["repo"]["adjacent_reports"])
    print(json.dumps(out,ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
