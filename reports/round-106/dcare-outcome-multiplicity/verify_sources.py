#!/usr/bin/env python3
"""Verify numeric registry fields and SHA-pinned public source captures."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent


def contains(page, needle):
    normalized = re.sub(r"\s+", " ", page).strip()
    assert needle in normalized, (needle, normalized[:100])


def verify_registry(path):
    obj = json.loads(path.read_text())
    protocol = obj["protocolSection"]
    assert protocol["identificationModule"]["nctId"] == "NCT03786471"
    current_registry = protocol["statusModule"]["lastUpdatePostDateStruct"]["date"]
    assert current_registry == "2025-01-30"
    outcomes = obj["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    measures = protocol["outcomesModule"]["otherOutcomes"]
    for collection, field in [(outcomes, "title"), (measures, "measure")]:
        q = next(x for x in collection if x[field].endswith("QOL-AD"))
        b = next(x for x in collection if x[field] == "Dementia Burden (Caregiver)")
        contains(q["description"], "13-item instrument scored 4-52")
        contains(b["description"], "MCSI, and PHQ-8 scales")
    c = next(x for x in outcomes
             if x["title"] == "Caregiver Self-Efficacy: 4-item Self-efficacy Scale"
             and x["timeFrame"].startswith("Average"))
    group_titles = {x["id"]: x["title"] for x in c["groups"]}
    a = next(x for x in c["analyses"] if x["groupIds"] == ["OG000", "OG002"])
    contains(group_titles["OG000"].casefold(), "health system")
    contains(group_titles["OG002"].casefold(), "usual care")
    assert [a[k] for k in ("paramValue", "ciLowerLimit", "ciUpperLimit", "pValue")] == [
        "0.70", "0.26", "1.14", "0.01"]
    contains(a["pValueComment"], "three pairwise comparisons")
    contains(a["pValueComment"], "three secondary outcomes")
    return {"last_update": current_registry, "comparison": "HSDC vs UC",
            "effect": 0.70, "ci95": [0.26, 1.14], "hochberg_p": 0.01,
            "family": 9, "qol_ad_range": [4, 52], "dbs_cg_scale": "PHQ-8"}


def verify_cache(folder):
    source = json.loads((HERE / "sources.json").read_text())
    result = {}
    for rec in source["assets"]:
        p = folder / rec["filename"]
        b = p.read_bytes()
        assert hashlib.sha256(b).hexdigest() == rec["sha256"], rec["filename"]
        info = {"sha256": rec["sha256"], "bytes": len(b)}
        if rec["kind"] == "pdf":
            assert b.startswith(b"%PDF")
            txt = subprocess.run(["pdftotext", "-layout", str(p), "-"],
                                 capture_output=True, check=True).stdout.decode("utf-8")
            pages = txt.split("\f")
            for page, phrases in rec["markers"].items():
                for phrase in phrases:
                    contains(pages[int(page) - 1], phrase)
            info["physical_pages_checked"] = sorted(int(i) for i in rec["markers"])
        elif rec["kind"] == "png":
            assert b.startswith(b"\x89PNG\r\n\x1a\n")
            info["check_type"] = "binary digest; labels independently read from the publisher figure"
        elif rec["kind"] == "registry":
            info["fields"] = verify_registry(p)
        elif rec["kind"] == "text_snapshot":
            for phrase in rec["markers"]:
                contains(b.decode("utf-8"), phrase)
            info["check_type"] = "field markers in local public-page excerpt; see URL for published view"
        result[rec["filename"]] = info
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--registry", type=Path)
    group.add_argument("--cache-dir", type=Path)
    args = parser.parse_args()
    out = verify_registry(args.registry) if args.registry else verify_cache(args.cache_dir)
    print(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False))


if __name__ == "__main__":
    main()
