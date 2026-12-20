#!/usr/bin/env python3
"""Validate recorded finite-scope originality checks; optional official-index snapshots (offline)."""
import argparse, csv, json, pathlib
p=argparse.ArgumentParser(); p.add_argument("--snapshots",type=pathlib.Path)
a=p.parse_args()
d=json.loads(pathlib.Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))
assert d["pin"]=="dfebb7b14e51956deaf86bdd44a6fa33fabbe089035450dd70dab80d8200e75f"
assert len(d["keys"])==len(set(d["keys"])) and all(len(k)>=2 for k in d["keys"])
for f,n in d["neighbors_exact_target_hits"].items():
    assert f.startswith("reports/round-") and n==0
for f,scope in d["public_catalog_snapshots"].items():
    assert len(scope["matches"])==len(d["keys"]) and all(count >= 0 for count in scope["matches"].values())
    if a.snapshots:
        with (a.snapshots/f).open(newline="",encoding="utf-8-sig") as fp:
            rows=list(csv.DictReader(fp))
        assert len(rows)==scope["rows"]
        def norm(x): return " ".join(str(x).split()).casefold()
        joined=[" ".join(norm(x) for x in row.values()) for row in rows]
        counts={k:sum(norm(k) in value for value in joined) for k in d["keys"]}
        assert counts==scope["matches"],(f,counts,scope["matches"])
print("R149 prior manifest PASS; scope:",d["n_paths"],"tree entries,",len(d["neighbors_exact_target_hits"]),"neighbor documents,",len(d["keys"]),"terms per checked catalog")
