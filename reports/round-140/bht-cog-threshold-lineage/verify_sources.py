#!/usr/bin/env python3
"""Offline integrity check of documented source locators and citation identity."""
from pathlib import Path
import json
from urllib.parse import urlsplit

loc=Path(__file__).parent
s=json.loads((loc/"sources.json").read_text())
x=json.loads((loc/"inputs.json").read_text())
r=(loc/"report-zh.md").read_text()
links=[]
for k,a in s["articles"].items():
    u=a["url"]
    assert u in r and urlsplit(u).scheme=="https" and not urlsplit(u).path.endswith(".pdf"),k
    assert len(a["locators"])>0
    links.append(urlsplit(u).hostname)
for k in ("tsai2018","loi2020","extended_bht2025"):
    assert s["articles"][k]["doi"]==x[k]["doi"]
assert x["implementation"]["uscf_ACCT_AD_instruction"]["cited_source_pmid"] in s["articles"]["tsai2018"]["index"]
assert len(s["prior_check"]["commit"])==64
assert s["prior_check"]["readable_candidate_files"]==s["prior_check"]["targeted_report_or_source_files"]
assert "印页 79" in r and "98.1%" in r
print(json.dumps({
 "source_records":len(links),
 "crosschecked_article_ids":3,
 "crosschecked_link_hosts":links,
 "fixed_repo_targeted_candidate_files":s["prior_check"]["readable_candidate_files"],
 "source_locations":"Main-article, official scholarly record and institution/publication landing pages; offline documentary pins."
},ensure_ascii=False,indent=2))
