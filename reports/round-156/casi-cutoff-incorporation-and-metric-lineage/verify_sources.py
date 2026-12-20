#!/usr/bin/env python3
"""Audit local provenance links and reference coverage, without fetching sources."""
import json
from pathlib import Path
from urllib.parse import urlparse


def main():
    here = Path(__file__).parent
    inputs = json.loads((here / "inputs.json").read_text(encoding="utf-8"))
    meta = json.loads((here / "sources.json").read_text(encoding="utf-8"))
    report = (here / "report-zh.md").read_text(encoding="utf-8")
    articles = meta["articles"]
    keys = (inputs["domestic"]["source_keys"] + inputs["roc"]["sources"]
            + [inputs["cox"]["source"], inputs["mdc"]["source"]])
    assert set(keys) == set(articles)
    approved_hosts = {
        "www.chinagp.net", "www.cambridge.org", "jkxl.cbpt.cnki.net", "karger.com",
        "pubmed.ncbi.nlm.nih.gov", "link.springer.com", "journals.plos.org",
    }
    for article in articles.values():
        u = urlparse(article["url"])
        assert u.scheme == "https" and u.netloc in approved_hosts
        assert article["url"] in report
        assert not any(x in u.path.lower() for x in (".pdf", "/figure", "/tables", "/download", "/file"))
        assert article["location"] and article["carrier"] and article["role"]
        assert bool(article.get("pmid")) != bool(article.get("doi"))
    prior = meta["prior_check"]
    assert len(prior["read_nearby_reports"]) == 37 == len(set(prior["read_nearby_reports"]))
    assert prior["tree_entries"] == 7204 and len(prior["query_windows"]) == 8
    print(json.dumps({
        "checked": "local provenance metadata and aggregate input references only",
        "registered_in_report": sorted(articles),
        "pinned_nearby_reports": len(prior["read_nearby_reports"]),
        "public_prior_query_windows": len(prior["query_windows"]),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
