#!/usr/bin/env python3
"""Optional offline check against already retained public CSV snapshots."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument("snapshot_directory",type=Path)
a=p.parse_args()
records=json.loads(Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))
out=[]
for s in records["snapshots"]:
    b=(a.snapshot_directory/s["file"]).read_bytes()
    rows=[" ".join(row).lower() for row in list(csv.reader(io.StringIO(b.decode("utf-8-sig"))))[1:]]
    vals={key:sum(all(x in row for x in key.split("|")) for row in rows) for key in records["keys"]}
    rec={"file":s["file"],"rows":len(rows),"sha256":hashlib.sha256(b).hexdigest(),"matches":vals}
    if rec!=s:
        raise SystemExit(f"Snapshot differs: {s['file']}")
    out.append(rec)
print(json.dumps(out,ensure_ascii=False,indent=2))
