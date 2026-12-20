#!/usr/bin/env python3
"""Check the local provenance package and input-to-source coverage without network access."""
import json
from pathlib import Path
from urllib.parse import urlparse


def main():
    here = Path(__file__).parent
    inp = json.loads((here/"inputs.json").read_text(encoding="utf-8"))
    meta = json.loads((here/"sources.json").read_text(encoding="utf-8"))
    report = (here/"report-zh.md").read_text(encoding="utf-8")
    articles = meta["articles"]
    groups = [inp["xie2014"], inp["xie2014"]["national_comparator"], inp["jining2026"],
              inp["transport_control"], *inp["independent_roc"]]
    used = {record[k] for record in groups for k in ("source","reference") if k in record}
    assert used == set(articles)
    allowed_hosts = {"onlinelibrary.wiley.com","alz-journals.onlinelibrary.wiley.com","ir.pku.edu.cn",
                     "journals.sagepub.com","cjournal.hep.com.cn","academic.oup.com"}
    for a in articles.values():
        u = urlparse(a["url"])
        assert u.scheme == "https" and u.netloc in allowed_hosts
        assert not any(x in u.path.lower() for x in (".pdf", "/figure", "/tables", "/download", "/file"))
        assert a["url"] in report and a["doi"] and a["carrier"] and a["locator"] and a["role"]
    prior=meta["prior_check"]
    assert len(prior["read_nearby_reports"]) == len(set(prior["read_nearby_reports"])) == 43
    assert prior["tree_entries"] == 7247 and len(prior["public_queries"]) == 6
    print(json.dumps({"checked":"local source mapping, not online reacquisition",
                      "registered_in_report":sorted(articles),
                      "pinned_prior_reports_read":43,
                      "public_query_windows":6},ensure_ascii=False,indent=2))


if __name__ == "__main__":
    main()
