#!/usr/bin/env python3
"""Check only the local article provenance coverage and prior-scan metadata."""
import json
from pathlib import Path
from urllib.parse import urlparse


def main():
    here=Path(__file__).parent
    keys=json.loads((here/"inputs.json").read_text(encoding="utf-8"))
    source=json.loads((here/"sources.json").read_text(encoding="utf-8"))
    report=(here/"report-zh.md").read_text(encoding="utf-8")
    assert set(source["articles"])=={r["source"] for r in keys.values()} | {keys["transport"]["cited_source"]}
    approved={"www.easap.asia","lawdata.com.tw","doi.org","onlinelibrary.wiley.com","pubmed.ncbi.nlm.nih.gov"}
    for a in source["articles"].values():
        u=urlparse(a["url"])
        assert u.scheme=="https" and u.netloc in approved
        assert not any(s in u.path.lower() for s in (".pdf","/figure","/tables","/download","/file"))
        assert a["locator"] and a["role"] and a["carrier"] and a["url"] in report
    p=source["prior_check"]
    assert len(set(p["read_nearby_reports"])) == len(p["read_nearby_reports"]) == 46
    assert p["tree_entries"]==7341 and len(p["queries"])==4
    print(json.dumps({"check_scope":"local provenance mapping",
          "registered_articles":sorted(source["articles"]),"read_adjacent_reports":46,
          "bounded_web_queries":4},indent=2))


if __name__=="__main__":
    main()
