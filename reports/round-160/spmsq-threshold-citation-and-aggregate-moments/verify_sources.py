#!/usr/bin/env python3
"""Verify the local links and source provenance without contacting sites."""
import json
from pathlib import Path
from urllib.parse import urlparse


def main():
    here=Path(__file__).parent
    data=json.loads((here/"inputs.json").read_text(encoding="utf-8"))
    meta=json.loads((here/"sources.json").read_text(encoding="utf-8"))
    report=(here/"report-zh.md").read_text(encoding="utf-8")
    nh=data["nursing_homes"]
    keys={data["nursing"]["source"],nh["source"],nh["reference_5_or_less_correct"],
          nh["tool_origin_reference"],nh["reliability_reference"]}
    assert keys==set(meta["articles"])
    allowed={"castjournals.cast.org.cn","link.springer.com","annals.edu.sg",
             "agsjournals.onlinelibrary.wiley.com","pubmed.ncbi.nlm.nih.gov"}
    for article in meta["articles"].values():
        u=urlparse(article["url"])
        assert u.scheme=="https" and u.netloc in allowed
        assert not any(p in u.path.lower() for p in (".pdf","/figure","/tables","/download","/file"))
        assert article["url"] in report and article["locator"] and article["role"] and article["carrier"]
    old=meta["prior_check"]
    assert len(old["read_nearby_reports"])==len(set(old["read_nearby_reports"]))==48
    assert old["tree_entries"]==7384 and len(old["queries"])==4
    print(json.dumps({"check_scope":"local provenance mapping","registered_sources":sorted(keys),
          "pinned_nearby_reports":48,"bounded_web_queries":4},indent=2))


if __name__=="__main__":
    main()
