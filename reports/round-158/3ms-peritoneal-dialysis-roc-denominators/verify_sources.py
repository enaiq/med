#!/usr/bin/env python3
"""Check local article linkage and source scope without network access."""
import json
from pathlib import Path
from urllib.parse import urlparse


def main():
    here=Path(__file__).parent
    a=json.loads((here/"inputs.json").read_text(encoding="utf-8"))
    s=json.loads((here/"sources.json").read_text(encoding="utf-8"))
    r=(here/"report-zh.md").read_text(encoding="utf-8")
    keys=set(a["source_chain"].values()) | {a["original"]["key"]}
    assert keys==set(s["articles"])
    hosts={"journals.plos.org","www.chinagp.net","www.sciencedirect.com","pubmed.ncbi.nlm.nih.gov"}
    for article in s["articles"].values():
        p=urlparse(article["url"])
        assert p.scheme=="https" and p.netloc in hosts
        assert not any(s in p.path.lower() for s in (".pdf","/figure","/tables","/download","/file"))
        assert article["url"] in r and article["locator"] and article["carrier"] and article["role"]
        assert bool(article.get("doi")) != bool(article.get("pmid"))
    old=s["prior_check"]
    assert len(old["read_nearby_reports"])==len(set(old["read_nearby_reports"]))==44
    assert old["tree_entries"]==7294 and len(old["queries"])==5
    print(json.dumps({"checked":"local citation coverage only","registered_articles":sorted(keys),
                      "adjacent_pinned_reports":44,"search_windows":5},indent=2))


if __name__=="__main__":
    main()
