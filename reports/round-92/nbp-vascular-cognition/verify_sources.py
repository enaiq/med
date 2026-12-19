#!/usr/bin/env python3
"""Verify public source provenance, SHA-256 and current page/field anchors."""
import argparse
import hashlib
import html
import json
import re
import subprocess
from pathlib import Path
import xml.etree.ElementTree as ET

BASE = Path(__file__).resolve().parent

def normal(s):
    s = re.sub(r"<[^>]+>", " ", s)
    return " ".join(html.unescape(s).split())

def check(where, body, words):
    for w in words:
        if w not in body:
            raise AssertionError(f"{where}: missing {w!r}")
    return True

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, required=True,
                        help="files named as cached_resources in sources.json")
    parser.add_argument("--protocol-doc", type=Path,
                        help="optional: locally obtained protocol, byte hash only")
    args = parser.parse_args()
    src = json.loads((BASE / "sources.json").read_text())
    checks = {}
    for r in src["cached_resources"]:
        p = args.cache / r["file"]
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        if digest != r["sha256"]:
            raise AssertionError(f"source hash changed: {p.name}")
        checks[p.name] = digest

    def txt(f):
        return (args.cache / f).read_text(errors="strict")

    def pdf(f, first, last=None):
        return " ".join(subprocess.check_output([
            "pdftotext", "-f", str(first), "-l", str(last or first), "-layout",
            str(args.cache / f), "-"
        ], text=True).split())

    age_words = ["Age, mean (SD), y", "68.0 (8.8)", "66.7 (7.7)"]
    definitive = check("Jia p3", pdf("jia2016.pdf", 3), ["aged 50–70 years", "ChiCTR-TRC-09000440"])
    age_printed = check("Jia p6", pdf("jia2016.pdf", 6), age_words)
    proof = check("Jia proof p6", pdf("jia-proof.pdf", 6), age_words)
    adl = next(x for x in subprocess.check_output(["pdftotext", "-f", "7", "-l", "7", "-layout",
        str(args.cache/"jia2016.pdf"), "-"], text=True).splitlines() if x.startswith("ADL "))
    adl_table = check("Jia p7 ADL row", adl, ["0.62", "0.80", "0.18", "0.70", "1.07", ".69"])

    who = txt("who.html")
    expected = {
        "DataList3_ctl01_TrialIDLabel": ["ChiCTR-TRC-09000440"],
        "DataList3_ctl01_Primary_sponsorLabel": ["Xuanwu Hospital"],
        "DataList3_ctl01_Date_registrationLabel": ["2009-06-29"],
        "DataList3_ctl01_Date_enrollementLabel": ["2008-09-01"],
        "DataList3_ctl01_Study_designLabel": ["Randomized parallel controlled trial"],
        "DataList3_ctl01_Target_sizeLabel": ["Treatment group:120;The control group:120;"],
        "DataList6_ctl01_Inclusion_criteriaLabel": ["More than 50 years old", "illiteracy group>17"],
        "DataList10_ctl01_Intervention_FreeTextLabel": ["placebo"],
        "DataList12_ctl01_Outcome_NameLabel": ["ADAS-Cog", "CIBIC-Plus"],
        "DataList14_ctl01_Outcome_NameLabel": ["ADL"]
    }
    for key, needles in expected.items():
        m = re.search(r'id="' + key + r'"[^>]*>(.*?)</span>', who, re.DOTALL)
        if not m:
            raise AssertionError(key)
        check(key, normal(m.group(1)), needles)
    check("WHO page update", normal(who), ["18 April 2017"])
    z = ET.fromstring(txt("acute-pm.xml")).find(".//result")
    if z is None or z.findtext("doi") != "10.1016/j.jstrokecerebrovasdis.2015.11.018":
        raise AssertionError("Zhao DOI")
    ztxt = normal(z.findtext("abstractText"))
    za = check("Zhao abstract", ztxt, ["170 patients", "86", "84", "30 days"])
    g24r = normal(txt("brainmed-guid2024.html"))
    g24 = check("2024 转载正文", g24r, ["整体认知功能和日常生活能力", "［77］"])
    stroke_site = check("CSS 2024 题录", normal(txt("stroke-guid2024.html")), ["20240501-01024"])
    gm = ET.fromstring(txt("guid2024-pm.xml")).find(".//result")
    if gm is None or gm.findtext("doi") != "10.3760/cma.j.cn112137-20240501-01024":
        raise AssertionError("2024 DOI metadata")
    g19 = check("2019 CMA 正文及 [55]", normal(txt("guid2019-y.html")), ["CIBIC-plus", "ADAS-cog", "281", "2015.04.010"])
    cochrane = check("Cochrane Jia clinical aggregate",pdf("cochrane2.pdf",27,31),["26086183","Jia 2016"])
    out = {"hash_verified": checks, "anchors": {
      "jia_final_eligibility_registration": definitive, "jia_final_age": age_printed,
      "jia_proof_age": proof, "jia_final_adl_magnitudes_and_p": adl_table,
      "who_registry_fields": sorted(expected), "zhao_publisher_abstract": za,
      "2024_guideline_text_reproduction_ref_77": g24, "2024_stroke_society_publication": stroke_site,
      "2024_guideline_doi_metadata": True, "2019_guideline_original_ref_55": g19,
      "cochrane_jia_entry": cochrane},
      "indexed_publisher_anchors_reviewed_separately": ["Zhao Methods: shared registry identifier", "2024 publisher issue: microcirculation passage and Jia reference 77", "Jia protocol: published age range and CIBIC-plus analysis rules"],
      "supplement_copy_hash_checked_in_this_run": False}
    if args.protocol_doc:
        digest = hashlib.sha256(args.protocol_doc.read_bytes()).hexdigest()
        if digest != src["supplemental_protocol"]["reviewed_copy_sha256"]:
            raise AssertionError("protocol binary differs")
        out["supplement_copy_hash_checked_in_this_run"] = True
    print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
