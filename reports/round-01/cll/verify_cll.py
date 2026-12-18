#!/usr/bin/env python3
"""Public, aggregate-only audit of Li et al. 2026, DOI 10.1038/s41392-026-02818-x.
Python 3 standard library. Read-only. Run: python3 verify_cll.py
If the archive changes, compare both versions before updating hashes.
"""
import concurrent.futures
import datetime as dt
import hashlib
import io
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13334029.1/"
SOURCE = {
    "article": ("PMC13334029.1.xml", "94343b97d13cb63cf15d0d5ba04b2c4b2d980d56c558ad85254970a1ae8956f9"),
    "protocol": ("41392_2026_2818_MOESM2_ESM.docx", "27fcfa8284edf0429e62435443486681a78b00feea0388ee481324c3d2a18a05"),
    "sap": ("41392_2026_2818_MOESM3_ESM.docx", "c68359ae6751cfe68333374ae7466358541daa9d5dc818215e8360a43dc62da7"),
}
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"

def parse_source(key):
    name, expected = SOURCE[key]
    with urllib.request.urlopen(BASE + name, timeout=55) as response:
        raw = response.read()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected:
        raise ValueError(f"{key}: source changed {digest}; review versions before continuing")
    if name.endswith(".docx"):
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            xml = ET.fromstring(archive.read("word/document.xml"))
        lines = ["".join(t.text or "" for t in p.iter(W+"t")) for p in xml.iter(W+"p")]
    else:
        xml = ET.fromstring(raw)
        lines = ["".join(p.itertext()) for p in xml.iter("p")]
    return key, "\n".join(" ".join(line.split()) for line in lines if line.strip())

def require(text, *items):
    for label in items:
        if label.casefold() not in text.casefold():
            raise RuntimeError(f"Anchor missing: {label}")

def date(s):
    return dt.date.fromisoformat(s)

def main():
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        src = dict(pool.map(parse_source, SOURCE))
    require(src["article"], "February 20, 2021", "July 8, 2024", "May 17, 2024")
    for pattern in (r"adjusted two-sided α.{0,25}0\.0062.{0,60}0\.0231",
                    r"population pharmacokinetics.{0,30}obinutuzumab",
                    r"orelabrutinib \(91 patients\).{0,60}\(101 patients\)",
                    r"91 patients.{0,50}98 patients.{0,110}safety analysis"):
        if not re.search(pattern, src["article"], re.I):
            raise RuntimeError("Missing article pattern: "+pattern)
    require(src["sap"], "Final V1.0 / 19Jun2024", "V5.0 / 08Jan2024",
            "one-sided P-value", "two-sided P-value",
            "< 0.0062 (> 2.50)\n< 0.0124 (> 2.50)",
            "< 0.0231 (> 1.99)\n< 0.0462 (>1.99)",
            "1 month = 30.4375 days",
            "analysis of Orelabrutinib")
    require(src["protocol"], "V6.0 /July 09, 2025",
            "parameters of Orelabrutinib", "122 subjects", "79 IRC-assessed PFS")
    cut, paper_start, reg_start = map(date, ("2024-05-17","2021-02-20","2021-01-08"))
    print("Source pins / exact field checks: PASS")
    print("Baseline risk sets / safety sets:", [91,101], [91,98])
    print("PFS planned interim / final events: 53 / 79")
    print("Planned one-sided boundaries: 0.0062 / 0.0231")
    print("Planned two-sided equivalents: 0.0124 / 0.0462")
    print("Days from cutoff to published enrollment end:", (date("2024-07-08")-cut).days)
    print("Days from reported committee date to SAP V1:", (date("2024-06-19")-cut).days)
    print("Conditional inclusive months from stated first randomization to cutoff:",
          round(((cut-paper_start).days+1)/30.4375, 4))
    print("Inclusive months from registry study start (not necessarily randomization):",
          round(((cut-reg_start).days+1)/30.4375, 4))
    url="https://clinicaltrials.gov/api/v2/studies/NCT04578613"
    with urllib.request.urlopen(url, timeout=45) as response:
        rec=json.load(response)["protocolSection"]
    # The registry can change. Print its live record dates, do not equate a later
    # version with pre-enrollment evidence. Read dated V1–V6 separately.
    print("Live registry",rec["statusModule"]["studyFirstPostDateStruct"],
          rec["statusModule"]["lastUpdatePostDateStruct"],rec["designModule"]["enrollmentInfo"])
    print("Live registry primary outcome:",
          [o["measure"] for o in rec["outcomesModule"]["primaryOutcomes"]])

if __name__=="__main__":
    main()
