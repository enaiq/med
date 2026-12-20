#!/usr/bin/env python3
"""Check the local source register and the aggregate input ledger."""

import json
import re
from pathlib import Path
from urllib.parse import urlsplit

root=Path(__file__).parent
load=lambda f:json.loads((root / f).read_text(encoding="utf-8"))
s=load("sources.json")
i=load("inputs.json")
report=(root / "report-zh.md").read_text(encoding="utf-8")
refs=dict(re.findall(r"(?m)^\[([a-z]+)\]: (https://\S+)\s*$",report))
assert s["round"]==i["round"]==162
assert len(s["baseline"])==64 and s["tree_entries"]==7470
assert s["scoped_reports_read"]==116
assert len(refs)==len(s["source_records"])==3
assert set(refs)=={row["id"] for row in s["source_records"]}
for row in s["source_records"]:
    v=urlsplit(row["url"])
    assert v.scheme=="https" and v.netloc and not re.search(r"\.pdf$|/download/",v.path,re.I)
    assert row["url"]==refs[row["id"]]
    assert "["+row["id"]+"]" in report.split("\n\n[cao]:",1)[0]
    assert row["fields"] and row["locator"]
z=i["cao2020"]["table2"]
assert [g["n"] for g in z["groups"]]==[60,65,72] and z["F"]=="8.385"
assert sum(g["n"] for g in z["groups"])==sum(i["cao2020"]["section2_3_total_score"]["patient_groups_n"])+60
assert sum(i["zhou2014"]["patient_groups_n"])==161 and i["zhou2014"]["formal_issue_abstract_only"]
assert s["citation_roles"][0]["cited_doi"]=="10.3969/j.issn.1671-7562.2017.02.022"
result={"round":s["round"],"baseline":s["baseline"],"source_ids":sorted(refs),
        "report_prior_count":s["scoped_reports_read"],"offline_publication_ledger_consistent":True}
print(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
