#!/usr/bin/env python3
"""Validate the published prior-search manifest and optional already-approved offline catalog snapshots."""
from pathlib import Path
import argparse,csv,json
p=argparse.ArgumentParser()
p.add_argument("--snapshots",type=Path)
a=p.parse_args()
d=json.loads(Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))
assert d["pin"]=="ae6137dc9d4a3c835006227156a9ef881dae8351a21205793d044aeefb49ab7f"
assert len(d["keys"])==len(set(d["keys"]))
assert all("20240312-00090" not in x and "NEJMoa2204925" not in x for x in d["neighbor_exact_hits"].values())
def norm(x): return " ".join(str(x).split()).casefold()
for f,v in d["public_snapshots"].items():
    assert set(v["matches"])==set(d["keys"])
    if not a.snapshots: continue
    with (a.snapshots/f).open(newline="",encoding="utf-8-sig") as fp:
        rows=list(csv.DictReader(fp))
    assert len(rows)==v["rows"]
    allrows=[" ".join(norm(e) for e in row.values()) for row in rows]
    assert {k:sum(norm(k) in txt for txt in allrows) for k in d["keys"]}==v["matches"]
print("PASS",d["n_paths"],"tree paths,",len(d["neighbor_exact_hits"]),"neighbor reads,",len(d["keys"]),"index keys")
