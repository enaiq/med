#!/usr/bin/env python3
"""Inspect exact-name provenance and optional offline public index snapshots."""
import argparse,csv,json
from pathlib import Path
p=argparse.ArgumentParser(); p.add_argument("--snapshots",type=Path)
a=p.parse_args()
d=json.loads(Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))
assert d["pin"]=="6ab0a67adffb286a7f964119be0bca7d5ac9c819843467dba3050740a5c9de60"
assert len(d["keys"])==len(set(d["keys"]))
checks=d["neighbor_exact_identifier_hits"]
assert "fonc.2025.1597123" in checks["reports/round-29/mb-pathology/report-zh.md"]
assert all("2095-9141.2021.04.010" not in keys and "2095-123X.2021.04.007" not in keys for keys in checks.values())
for f,v in d["public_catalog_snapshots"].items():
    assert set(v["matches"])==set(d["keys"])
    if not a.snapshots: continue
    with (a.snapshots/f).open(newline="",encoding="utf-8-sig") as fp:
        rows=list(csv.DictReader(fp))
    def norm(x): return " ".join(str(x).split()).casefold()
    out=[" ".join(norm(x) for x in row.values()) for row in rows]
    assert len(out)==v["rows"]
    assert {k:sum(norm(k) in item for item in out) for k in d["keys"]}==v["matches"]
print("PASS: pinned tree",d["repo_paths"],"entries,",len(checks),"reads,",len(d["keys"]),"keys per catalog")
