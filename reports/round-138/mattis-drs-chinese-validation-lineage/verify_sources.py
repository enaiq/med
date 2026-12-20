#!/usr/bin/env python3
"""Offline check of the retained source manifest and cross-file citation keys."""
import json
from pathlib import Path
from urllib.parse import urlsplit

root=Path(__file__).parent
meta=json.loads((root/"sources.json").read_text())
inp=json.loads((root/"inputs.json").read_text())
report=(root/"report-zh.md").read_text()
s=meta["sources"]
pdd=inp["pdd_bibliography_check"]
assert s["Qian2021"]["doi"] in inp["source"]
assert s["Yu2023"]["doi"] in inp["review_guo_c14_figure2"]["source"]
assert s["Chen2018"]["doi"]==pdd["review_doi"]
assert s["Dujardin2006"]["doi"]==pdd["review_referenced_trial_doi"]
assert s["Llebaria2008"]["doi"]==pdd["numbers_matching_diagnostic_article_doi"]
assert s["Dujardin2006"]["doi"]!=s["Llebaria2008"]["doi"]
assert int(pdd["review_printed_reference"])==33
pdf=s["Qian2021"]["verified_pdf"]
assert pdf["pages"]==5 and pdf["bytes"]>0 and len(pdf["sha256"])==64
versions=meta["qian_preprint_versions"]
assert [v["v"] for v in versions]==list(range(1,7))
assert all(v["aggregate_n"]==sum(x["n"] for x in inp["groups"]) for v in versions)
assert all(v["last_roc_sentence_target"]==inp["roc_contrasts"][1] for v in versions)
assert all(v["roc_conceptualization_vs_memory"]==[0.670,0.823,0.005] for v in versions)
links={}
for key,record in s.items():
    url=next(record[k] for k in ("official","official_record","index") if k in record)
    assert url in report,(key,url)
    host=urlsplit(url).netloc
    assert url.startswith("https://") and host and "/pdf" not in urlsplit(url).path.lower()
    links[key]=host
previous=meta["previous_screen"]["repository"]
assert len(previous["ref"])==64
assert previous["targeted_files"]==previous["readable_after_retry"]
print(json.dumps({
 "article_count":len(s),
 "reference_hosts_in_report":links,
 "qian_preprint_version_sequence":[v["v"] for v in versions],
 "article_layout_pin":{"pages":pdf["pages"],"bytes":pdf["bytes"],"sha256":pdf["sha256"]},
 "repository_candidate_files":previous["readable_after_retry"],
 "method":"Offline consistency check of recorded source observations, transcribed aggregates and report links"
},ensure_ascii=False,indent=2))
