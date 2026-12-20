#!/usr/bin/env python3
"""Confirm the frozen local source ledger and citations; no web access."""

import json
import re
from pathlib import Path
from urllib.parse import urlsplit

root = Path(__file__).parent
load = lambda name: json.loads((root / name).read_text(encoding="utf-8"))
sources = load("sources.json")
inputs = load("inputs.json")
report = (root / "report-zh.md").read_text(encoding="utf-8")
refs = dict(re.findall(r"(?m)^\[([a-z]+)\]: (https://\S+)\s*$", report))
assert sources["round"] == inputs["round"] == 161
assert len(sources["pin"]) == 64 and sources["review_path_count"] == 7427
assert sources["scoped_reports_read"] == 101
assert all(r["fields"] and r["locator"] and r["publication"] for r in sources["source_records"])
assert len(refs) == len(sources["source_records"]) == 10
assert set(refs) == {r["id"] for r in sources["source_records"]}
for row in sources["source_records"]:
    url = urlsplit(row["url"])
    assert url.scheme == "https" and url.netloc
    assert not re.search(r"\.pdf$|/download/|/system/files/", url.path, re.I)
    assert refs[row["id"]] == row["url"]
    assert ("["+row["id"]+"]") in report.split("\n\n[wu]:",1)[0]
assert [g["n"] for g in inputs["published_wu_abstract"]["groups"]] == [38,30]
assert inputs["published_wu_abstract"]["icc_range"] == ["0.810","0.996"]
assert inputs["published_lam_table_1"]["n"] == [31,39]
assert inputs["published_lam_table_1"]["rows"]["age"]["group_means"] == ["79.3","81.23"]
assert len(inputs["published_chu_table_3"]["score_cut_points"]) == 10
assert inputs["published_pan_aggregate"]["n_results"] == 5557
print(json.dumps({"round":sources["round"],"baseline":sources["pin"],
  "citation_ids":sorted(refs),"sources":len(refs),
  "scoped_reports":sources["scoped_reports_read"],
  "offline_publication_ledger_consistent":True},indent=2,sort_keys=True))
