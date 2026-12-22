#!/usr/bin/env python3
"""Compare printed bibliography strings and official author order."""
import json
from pathlib import Path

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
doi_display = [
    {
        "number": row["number"],
        "html_matches_original": row["html"] == row["original"],
        "pdf_matches_original": row["pdf"] == row["original"],
        "html_matches_pdf": row["html"] == row["pdf"],
    }
    for row in d["doi_display"]
]
identity = d["identity_check"]
author_positions = []
for row in identity["references"]:
    ranks = [identity["canonical_authors"].index(x) + 1 for x in row["authors_prefix"]]
    author_positions.append({
        "number": row["number"],
        "official_author_positions": ranks,
        "same_official_doi_in_both_versions": (
            row["html_doi"] == row["pdf_doi"] == identity["original_doi"]
        ),
    })
print(json.dumps({
    "doi_display": doi_display,
    "distinct_citation_numbers": len({x["number"] for x in identity["references"]}),
    "distinct_source_dois": len({x["html_doi"] for x in identity["references"]} | {
        x["pdf_doi"] for x in identity["references"]
    }),
    "author_positions": author_positions,
}, ensure_ascii=False, indent=2, sort_keys=True))
