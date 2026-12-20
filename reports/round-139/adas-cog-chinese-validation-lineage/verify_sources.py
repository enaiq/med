#!/usr/bin/env python3
"""Offline check: identifier and citation consistency for the verified public record."""
import json
from pathlib import Path
from urllib.parse import urlsplit

root=Path(__file__).parent
src=json.loads((root/"sources.json").read_text())
inp=json.loads((root/"inputs.json").read_text())
rpt=(root/"report-zh.md").read_text()
articles=src["publications"]
for k,p in (("li_luo_2020","li_luo_2020"),("yang_2019","yang2019"),("jiang_2020","jiang2020")):
    assert articles[k]["doi"]==inp[p]["doi"]
for row in ("li_luo_2020","li_2009","cn_guideline_2018","cn_consensus_2026",
            "rosen_1984","kueper_2018","adni_clinical","yang_2019","jiang_2020","stroke_meta","roman_1993"):
    record=articles[row]
    u=record.get("official",record.get("publisher_en"))
    assert u in rpt and urlsplit(u).scheme=="https" and not urlsplit(u).path.lower().endswith(".pdf"),row
    assert all(record["locators"])
assert articles["li_luo_2020"]["publisher_cn"] in rpt
assert "2930.14" in rpt and "2787.64" in rpt and "15.5" in rpt
assert all(name in rpt for name in inp["li_luo_2020"]["case_standard_labels"].values())
repo=src["prior_check"]["repo"]
assert len(repo["commit"])==64 and repo["retrieved"]==repo["targeted_report_or_source_files"]
print(json.dumps({
 "declared_publication_and_source_records":len(articles),
 "matching_article_ids_between_inputs_and_source_manifest":3,
 "key_report_links_crosschecked":12,
 "review_baseline_commit":repo["commit"],
 "fixed_repo_candidate_files_read":repo["retrieved"],
 "scope":"Offline consistency check of source manifest, publication locators and public aggregate inputs; public page reads are documented separately."
},ensure_ascii=False,indent=2))
