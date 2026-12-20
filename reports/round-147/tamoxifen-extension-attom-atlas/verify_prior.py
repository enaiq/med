#!/usr/bin/env python3
"""Offline verification against retained public index snapshots."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument("index_directory",type=Path)
a=p.parse_args()
d=json.loads(Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))
ver=[]
for record in d["snapshots"]:
    name=record["file"]
    b=(a.index_directory/name).read_bytes()
    lines=[" ".join(r).lower() for r in list(csv.reader(io.StringIO(b.decode("utf-8-sig"))))[1:]]
    found={k:sum(all(t in row for t in k.split("|")) for row in lines) for k in d["keys"]}
    x={"file":name,"rows":len(lines),"sha256":hashlib.sha256(b).hexdigest(),"matches":found}
    if x!=record:
        raise SystemExit(f"Changed local snapshot: {name}")
    ver.append(x)
print(json.dumps(ver,ensure_ascii=False,indent=2))
